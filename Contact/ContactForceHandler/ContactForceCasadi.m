function [Kc,Fc,Gap,ContactFun] = ContactForceCasadi(Body1,Body2,ContactType,ContactVariable,CalculateStiffness)

    % Contact force and stiffness via CasADi, the function is built once per contact pair and reused (clear ContactForceCasadi to rebuild)
    % ContactVariable: penalty or structure with .Penalty, .Smoothing (0 = hard penalty), .Mapped (true needs less memory)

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

        % bodies' own symbols are used, when they are available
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

    % Evaluation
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


function out = ifelse(c, a, b)

    if c, out = a; else, out = b; end


function tf = IsCasadiSym(x)

    tf = isa(x,'casadi.SX') || isa(x,'casadi.MX');


function s = BodySym(Body, name)

    % symbolic variables of the body, if they exist

    if isfield(Body, [name 'Sym'])
        s = Body.([name 'Sym']);
    else
        s = Body.(name);
    end
    s = s(:);


function tf = IsPureSX(x)

    tf = isa(x,'casadi.SX') && x.is_symbolic();
