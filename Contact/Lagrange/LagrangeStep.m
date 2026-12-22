function [u,deltaf,Gap,Settings,ff] = LagrangeStep(Bodies,ContactType,ContactVariable,Ke,Fe,Fext,Reference,AppliedDisp)
% One Newton step of two or three bodies with multiplier-based contact.
% Equilibrium is  Fe - Fext - G'*F = 0  with G = dg/dq and the contact forces F.
% With h = g + (F - Shift)/Penalty the contact condition is
%   F >= 0, h >= 0, F*h = 0    unilateral contact
%   h = 0                      ContactVariable.Equality, tied points
%   Lagrange          : h = g
%   PerturbedLagrange : Shift = 0
%   AugmentedLagrange : Shift = Lambda, updated by UpdateMultipliers after the Newton loop
% The displacements and the contact forces are solved together.
%
%   Reference   : force that scales the residual deltaf
%   AppliedDisp : prescribed increments of the constrained DOFs (optional)
%   u           : increments of all DOFs
%   ff          : residual of all DOFs, the reactions at the constrained ones

    Settings = LagrangeSettings(ContactVariable,Bodies);

    bc = cellfun(@(Body) logical(Body.bc(:)'), Bodies(:)', 'UniformOutput', false);
    bc = [bc{:}];
    u = zeros(numel(bc),1);
    if nargin >= 8 && ~isempty(AppliedDisp)
        u(~bc) = AppliedDisp(~bc);
    end

    Compliance = 1/Settings.Penalty;
    Shift = zeros(size(Settings.Lambda));
    Force = Settings.Lambda;
    switch ContactType
        case "Lagrange"
            Compliance = 0;
        case "AugmentedLagrange"
            Shift = Settings.Lambda;
            if ~isempty(Settings.Force)
                Force = Settings.Force;
            end
    end

    if ~all(cellfun(@(Body) isreal(Body.q) && all(isfinite(full(Body.q))), Bodies))
        % the iteration has diverged, the calling script restarts from its best state
        deltaf = NaN;
        ff = NaN(size(u));
        Gap = struct('Total',NaN,'Maximum',NaN,'Area',NaN,'Points',zeros(0,4));
        if ContactType == "AugmentedLagrange"
            Settings.Force = Settings.Lambda;
        else
            Settings.Lambda(:) = 0;
        end
        return
    end
    [g,G,Active,Gap,Settings.Faces] = AllConstraints(Bodies,Settings,Force);

    % points where both surfaces are fixed can't carry a constraint
    movable = any(abs(G(:,bc)) > 1e-6,2);
    activeIds = find(Active);
    Active(activeIds(~movable)) = false;
    G = G(movable,:);
    Gb = G(:,bc);
    F = Force(Active);

    ff = Fe - Fext - G'*F;
    Kg = GeometricStiffness(Bodies,Settings,Active,F); % turning of the contact normals

    % the prescribed increments act on the residual and on the gap
    r = Fe - Fext + (Ke - Kg)*u;
    deltaf = (r(bc) - Gb'*F)/Reference;
    h = g(Active) + G*u + Compliance*(F - Shift(Active)); % contact condition now

    if Settings.Equality
        [u0,FNew,missing,Settings] = EqualityStep(Ke(bc,bc) - Kg(bc,bc),r(bc),Gb,h,F,Compliance,Settings,Active);
    else
        [u0,FNew,missing] = UnilateralStep(Ke(bc,bc),Kg(bc,bc),r(bc),Gb,h,F,Compliance);
    end

    % printStatus compares every entry of deltaf with the residual tolerance,
    % which is not known here, so the contact condition is added in the same
    % units: the contact force that is still missing
    deltaf = [deltaf; missing/Reference];
    u(bc) = u0;

    Force = zeros(size(Force));
    Force(Active) = FNew;
    if ContactType == "AugmentedLagrange"
        Settings.Force = Force;
    else
        Settings.Lambda = Force;
    end
end

function [x,F,missing,Settings] = EqualityStep(K,r,G,h,Fold,Compliance,Settings,Active)
% K*x + r - G'*F = 0 and h + G*x + Compliance*(F - Fold) = 0.
% There are usually more tied points than the elements can follow. Enforcing
% all of them locks the bodies, therefore only independent combinations of
% the points are used, W'*h = 0 and F = W*(...). They are selected in the first
% step: combinations that need little force to be closed (RankTolerance).
    if isempty(Settings.Combinations)
        S = G*(-Solving(K,G'));
        [Q,D] = eig((S + S')/2,'vector');
        keep = D > Settings.RankTolerance*max(D);
        Settings.Combinations = zeros(numel(Active),nnz(keep));
        Settings.Combinations(Active,:) = Q(:,keep);
        fprintf('Equality contact: %d independent constraints for %d tied points\n',nnz(keep),nnz(Active));
    end
    W = Settings.Combinations(Active,:);

    GW = W'*G;
    x0 = Solving(K,r);
    KG = -Solving(K,GW');
    S = GW*KG + Compliance*eye(size(W,2));
    F = -W*(S\(W'*(h - Compliance*Fold) + GW*x0));
    x = x0 + KG*(W'*F);
    missing = (W'*h)./abs(diag(S));
end

function [x,F,missing] = UnilateralStep(Ke,Kg,r,G,h,Fold,Compliance)
% Minimises x'*K*x/2 + r'*x with h + G*x + Compliance*(F - Fold) >= 0. In the
% variables of the Cholesky factor of K this is a least-distance problem,
% which lsqnonneg solves for the forces F >= 0 (Lawson & Hanson, LDP).
    d = 1./sqrt(max(abs(diag(Ke)),realmin));
    Scaled = @(K) (d.*K.*d' + (d.*K.*d')')/2;
    [R,indefinite] = chol(Scaled(Ke - Kg));
    if indefinite % a descent direction needs a positive definite stiffness
        [R,indefinite] = chol(Scaled(Ke));
    end
    if indefinite
        [V,D] = eig(Scaled(Ke),'vector');
        [~,R] = qr(sqrt(max(abs(D),1e-12*max(abs(D)))).*V');
    end

    x = -d.*(R\(R'\(d.*r)));
    F = zeros(size(h));
    missing = F;
    if isempty(h)
        return
    end

    Y = [R'\(d.*G'); sqrt(Compliance)*eye(numel(h))];
    hFree = h - Compliance*Fold + G*x;
    S = sum(Y.^2,1)'; % displacement of a point under its own unit force
    if any(hFree < 0)
        a = 1./sqrt(S); % scaling of the points and of the gaps
        b = max(-hFree.*a);
        E = [Y.*a'; -(hFree.*a/b)'];
        f = [zeros(size(Y,1),1); 1];
        z = lsqnonneg(E,f);
        rest = f(end) - E(end,:)*z;
        F = a.*z*(b/rest);
        x = x + d.*(R\(Y(1:numel(x),:)*F));
    end
    missing = Fold - max(0,Fold - h./S);
end

function Kg = GeometricStiffness(Bodies,Settings,Active,LambdaA)
% sum of Lambda * d2g/dq2 over the active points of all contact pairs
    Pairs = ContactPairs(Bodies);
    Dofs = cellfun(@(Body) Body.TotalDofs, Bodies);
    offset = [0 cumsum(Dofs(:)')];
    Kg = zeros(offset(end));
    Force = zeros(size(Active));
    Force(Active) = LambdaA;
    first = 0;
    for k = 1:size(Pairs,1)
        Slave = Bodies{Pairs(k,1)};
        Master = Bodies{Pairs(k,2)};
        n = size(Slave.IsoData,1);
        ids = find(Active(first + (1:n)));
        if ~isempty(ids)
            dofs = [offset(Pairs(k,1)) + (1:Slave.TotalDofs), offset(Pairs(k,2)) + (1:Master.TotalDofs)];
            [~,~,Kpair] = FacetGaps(Slave,Master,ids,Settings.Faces(first + ids),Force(first + ids));
            Kg(dofs,dofs) = Kg(dofs,dofs) + Kpair;
        end
        first = first + n;
    end
end
