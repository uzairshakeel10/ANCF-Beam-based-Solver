function [Kc,Fc,Gap,ContactFun] = ContactForceCasadi(Body1,Body2,ContactType,ContactVariable,CalculateStiffness)
% Contact force and stiffness built as a CasADi Function.
%
% Body1.q, Body2.q, Body1.u and Body2.u are replaced by CasADi SX variables
% (Body.qSym / Body.uSym when available), the whole contact chain
% (selection, projection, iso-coordinates, contact law, assembly) is
% evaluated symbolically with the *_Casadi functions, and
%
%   ContactFun : (q1,u1,q2,u2,penalty,smoothing)
%                -> (Kc, Fc, GapTotal, GapMaximum, GapPoints, GapActive)
%
% with Kc = jacobian(Fc,[q1;q2]). The Function is built once per body pair /
% contact roles / contact law and cached (clear ContactForceCasadi to rebuild
% it, e.g. after changing the mesh). The penalty and smoothing values are
% Function inputs, so changing them does not trigger a rebuild.
%
% ContactVariable:
%   numeric  : penalty parameter (original hard penalty law)
%   struct   : .Penalty   penalty parameter
%              .Smoothing width of the smoothed penalty ramp (default 0 =
%                         original hard law). Smoothing > 0 uses the smoothed
%                         law (separate cached Function); the value itself is
%                         a runtime input.
%              .Mapped    true (default): one CasADi function per surface
%                         point, mapped over all points inside an MX graph;
%                         memory no longer grows with the number of points.
%                         false: one SX graph holding every point (runs
%                         out of memory on larger meshes).
%
% Evaluation at the current Body1.q, Body1.u, Body2.q, Body2.u:
%   - numeric q/u  -> Kc, Fc numeric; Gap struct with numeric fields
%   - SX/MX  q/u   -> Kc, Fc symbolic; Gap struct with symbolic fields
%
% Gap fields: Total, Maximum, Area (NaN), Points, Active.
%   numeric : Points = [PointProjected |gap|] of the penetrating points only
%   symbolic: Points is n x 4 for all candidate points, Active flags them

    import casadi.*

    persistent Cache
    if isempty(Cache)
        Cache = containers.Map('KeyType','char','ValueType','any');
    end

    if nargin < 5 || isempty(CalculateStiffness)
        CalculateStiffness = true;
    end

    [Penalty, Smoothing, Mapped] = ContactParameters(ContactVariable);
    Smooth = Smoothing > 0;

    % CasADi version of the contact law (e.g. Penalty -> Penalty_Casadi)
    ContactTypeName = func2str(ContactType);
    ContactTypeCasadiName = ContactTypeName + "_Casadi";
    if exist(ContactTypeCasadiName,'file') ~= 2
        error("Contact type '%s' has no CasADi implementation (%s.m).", ContactTypeName, ContactTypeCasadiName);
    end
    ContactTypeCasadi = str2func(ContactTypeCasadiName);

    n1 = Body1.TotalDofs;
    n2 = Body2.TotalDofs;

    key = sprintf('%s|%s|%d|%d|%s|%s|%d|%d|%s|smooth%d|K%d|map%d', ...
        Body1.Name, Body1.ContactRole, n1, size(Body1.BodyFaces,1), ...
        Body2.Name, Body2.ContactRole, n2, size(Body2.BodyFaces,1), ...
        ContactTypeName, Smooth, logical(CalculateStiffness), Mapped);

    if isKey(Cache,key)
        ContactFun = Cache(key);
    else
        fprintf('Building CasADi contact function (%s <-> %s, %s law, %s) ...\n', ...
            Body1.Name, Body2.Name, string(ifelse(Smooth,'smoothed','hard')), ...
            string(ifelse(Mapped,'mapped','single graph')));
        tBuild = tic;

        % Build on the bodies' own SX symbols (Body.qSym / Body.uSym from the
        % mesh) when available, so symbolic results are expressed in them.
        % Mapped build: MX symbols (the per-point SX functions are called
        % inside an MX graph).
        syms = {BodySym(Body1,'q'), BodySym(Body1,'u'), BodySym(Body2,'q'), BodySym(Body2,'u')};
        if Mapped
            q1 = MX.sym('q1',n1,1);
            u1 = MX.sym('u1',n1,1);
            q2 = MX.sym('q2',n2,1);
            u2 = MX.sym('u2',n2,1);
        elseif all(cellfun(@IsPureSX, syms))
            [q1,u1,q2,u2] = syms{:};
        else
            q1 = SX.sym('q1',n1,1);
            u1 = SX.sym('u1',n1,1);
            q2 = SX.sym('q2',n2,1);
            u2 = SX.sym('u2',n2,1);
        end

        if Mapped
            Settings.Penalty   = MX.sym('penalty');
            Settings.Smoothing = MX.sym('smoothing');
        else
            Settings.Penalty   = SX.sym('penalty');
            Settings.Smoothing = SX.sym('smoothing');
        end
        Settings.Smooth    = Smooth;
        Settings.Mapped    = Mapped;

        B1 = Body1;  B1.q = q1;  B1.u = u1;
        B2 = Body2;  B2.q = q2;  B2.u = u2;

        [FcS,GapS] = ContactForce_Casadi(B1,B2,Settings,ContactTypeCasadi);

        if CalculateStiffness
            KcS = jacobian(FcS,[q1; q2]);
        else
            KcS = q1(1) * zeros(n1+n2,n1+n2);   % SX or MX zeros
        end

        ContactFun = Function('ContactForceCasadi', ...
            {q1,u1,q2,u2,Settings.Penalty,Settings.Smoothing}, ...
            {KcS,FcS,GapS.Total,GapS.Maximum,GapS.Points,GapS.Active}, ...
            {'q1','u1','q2','u2','penalty','smoothing'}, ...
            {'Kc','Fc','GapTotal','GapMaximum','GapPoints','GapActive'});

        Cache(key) = ContactFun;
        fprintf('... done in %.2f s\n', toc(tBuild));
    end

    % ---------------- evaluation ----------------
    inputs = {Body1.q(:), Body1.u(:), Body2.q(:), Body2.u(:), Penalty, Smoothing};
    symbolic = any(cellfun(@IsCasadiSym, inputs(1:4)));

    [Kc,Fc,GapTotal,GapMaximum,GapPoints,GapActive] = ContactFun(inputs{:});

    Gap.Area = NaN;
    if symbolic
        Gap.Total   = GapTotal;
        Gap.Maximum = GapMaximum;
        Gap.Points  = GapPoints;
        Gap.Active  = GapActive;
    else
        Kc = full(Kc);
        Fc = full(Fc);
        GapActive   = full(GapActive) > 0.5;
        GapPoints   = full(GapPoints);
        Gap.Total   = full(GapTotal);
        Gap.Maximum = full(GapMaximum);
        Gap.Points  = GapPoints(GapActive,:);
        Gap.Active  = GapActive;
    end
end

function [Penalty, Smoothing, Mapped] = ContactParameters(ContactVariable)
    Mapped = true;
    if isstruct(ContactVariable)
        Penalty = ContactVariable.Penalty;
        Smoothing = 0;
        if isfield(ContactVariable,'Smoothing') && ~isempty(ContactVariable.Smoothing)
            Smoothing = ContactVariable.Smoothing;
        end
        if isfield(ContactVariable,'Mapped') && ~isempty(ContactVariable.Mapped)
            Mapped = logical(ContactVariable.Mapped);
        end
    else
        Penalty = ContactVariable;
        Smoothing = 0;
    end
end

function out = ifelse(c, a, b)
    if c, out = a; else, out = b; end
end

function tf = IsCasadiSym(x)
    tf = isa(x,'casadi.SX') || isa(x,'casadi.MX');
end

function s = BodySym(Body, name)
% Body.qSym / Body.uSym if present, otherwise Body.q / Body.u
    if isfield(Body, [name 'Sym'])
        s = Body.([name 'Sym']);
    else
        s = Body.(name);
    end
    s = s(:);
end

function tf = IsPureSX(x)
    tf = isa(x,'casadi.SX') && x.is_symbolic();
end
