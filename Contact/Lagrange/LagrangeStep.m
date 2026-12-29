function [u,deltaf,Gap,Settings,ff] = LagrangeStep(Bodies,ContactType,ContactVariable,Ke,Fe,Fext,Reference,AppliedDisp)

    Settings = LagrangeSettings(ContactVariable,Bodies);

    % Boundary conditions of all bodies
    bc = [];
    diverged = false;
    for ii = 1:numel(Bodies)
        bc = [bc logical(Bodies{ii}.bc(:)')];
        diverged = diverged || ~isreal(Bodies{ii}.q) || ~all(isfinite(full(Bodies{ii}.q)));
    end
    bc = logical(bc);

    u = zeros(numel(bc),1);
    if nargin > 7 && ~isempty(AppliedDisp) % prescribed displacements
        u(~bc) = AppliedDisp(~bc);
    end

    % Contact condition: h = g + Compliance*(Force - Shift)
    switch ContactType
        case "Lagrange"
            Compliance = 0;
            Shift = zeros(size(Settings.Lambda));
            Force = Settings.Lambda;

        case "AugmentedLagrange"
            Compliance = 1/Settings.Penalty;
            Shift = Settings.Lambda; % is updated in UpdateMultipliers
            Force = Settings.Lambda;
            if ~isempty(Settings.Force)
                Force = Settings.Force;
            end

        otherwise % "PerturbedLagrange"
            Compliance = 1/Settings.Penalty;
            Shift = zeros(size(Settings.Lambda));
            Force = Settings.Lambda;
    end

    if ~all(isfinite(Force)) % the previous iteration has diverged, backtracking starts without contact forces
        Force(:) = 0;
    end

    if diverged % the calling script restarts from its best state
        deltaf = NaN;
        ff = NaN(size(u));
        Gap.Total = NaN;
        Gap.Maximum = NaN;
        Gap.Area = NaN;
        Gap.Points = zeros(0,4);
        if ContactType == "AugmentedLagrange"
            Settings.Force = Settings.Lambda;
        else
            Settings.Lambda(:) = 0;
        end
        return
    end

    % Gaps and their derivatives
    [g,G,Active,Gap,Settings.Faces] = AllConstraints(Bodies,Settings,Force);

    % Points, where both surfaces are fixed, can't carry a constraint
    movable = any(abs(G(:,bc)) > 1e-6,2);
    ActiveIds = find(Active);
    Active(ActiveIds(~movable)) = false;
    G = G(movable,:);
    G_bc = G(:,bc);
    F = Force(Active);

    % Stiffness due to the turning of the contact normals
    Kg = GeometricStiffness(Bodies,Settings,Active,F); 

    % Friction acts as external force as well
    if Settings.FrictionType ~= "None"
        if Settings.FrictionStart % beginning of the loading step: friction of the previous one
            Fext = Fext + Settings.FrictionLoad;
        else
            [Ff,Kf,Settings] = FrictionForce(Bodies,Settings,Active);
            Fext = Fext + Ff;
            Ke = Ke - Kf;
            Settings.FrictionLoad = Ff;
        end
    end

    ff = Fe - Fext - G'*F; % contact forces as external force

    % Calculations, prescribed displacements are moved to the right-hand side
    r = Fe - Fext + (Ke - Kg)*u;
    r_bc = r(bc);
    h = g(Active) + G*u + Compliance*(F - Shift(Active)); 
    deltaf = (r_bc - G_bc'*F)/Reference;

    if Settings.Equality
        [u_bc,F,missing,Settings] = EqualityStep(Ke(bc,bc) - Kg(bc,bc),r_bc,G_bc,h,F,Compliance,Settings,Active);
    else
        [u_bc,F,missing] = UnilateralStep(Ke(bc,bc),Kg(bc,bc),r_bc,G_bc,h,F,Compliance);
    end

    u(bc) = u_bc;
    deltaf = [deltaf; missing/Reference]; % the missing contact force has to vanish as well (checked in printStatus)

    % Saving for the next iteration
    Force = zeros(size(Force));
    Force(Active) = F;
    if ContactType == "AugmentedLagrange"
        Settings.Force = Force;
    else
        Settings.Lambda = Force;
    end


function [u_bc,F,missing,Settings] = EqualityStep(K_bc,r_bc,G_bc,h,F_old,Compliance,Settings,Active) % gap = 0

    % There are more tied points than the elements can follow, all of them would lock the bodies.
    % Only independent combinations of the points are used, they are chosen in the first step
    if isempty(Settings.Combinations)
        S = G_bc*(-Solving(K_bc,G_bc')); % gaps due to unit contact forces
        [Q,D] = eig((S + S')/2,'vector');
        keep = D > Settings.RankTolerance*max(D);

        Settings.Combinations = zeros(numel(Active),nnz(keep));
        Settings.Combinations(Active,:) = Q(:,keep);
        fprintf('Equality contact: %d independent constraints for %d tied points\n',nnz(keep),nnz(Active));
    end
    W = Settings.Combinations(Active,:);

    GW = W'*G_bc;
    u_free = Solving(K_bc,r_bc); % without contact forces
    u_unit = -Solving(K_bc,GW'); % due to unit contact forces
    S = GW*u_unit + Compliance*eye(size(W,2));

    F = -W*(S\(W'*(h - Compliance*F_old) + GW*u_free)); % contact forces
    u_bc = u_free + u_unit*(W'*F);

    missing = (W'*h)./abs(diag(S));


function [u_bc,F,missing] = UnilateralStep(Ke_bc,Kg_bc,r_bc,G_bc,h,F_old,Compliance) % gap >= 0 and force >= 0

    % Scaling of DOFs
    d = 1./sqrt(max(abs(diag(Ke_bc)),realmin));

    [R,indefinite] = chol(ScaleMatrix(Ke_bc - Kg_bc,d));
    if indefinite % the solution needs a positive definite stiffness
        [R,indefinite] = chol(ScaleMatrix(Ke_bc,d));
    end
    if indefinite
        [V,D] = eig(ScaleMatrix(Ke_bc,d),'vector');
        [~,R] = qr(sqrt(max(abs(D),1e-12*max(abs(D)))).*V');
    end

    u_bc = -d.*(R\(R'\(d.*r_bc))); % without contact forces
    F = zeros(size(h));
    missing = F;

    if ~isempty(h)

        Y = [R'\(d.*G_bc'); sqrt(Compliance)*eye(numel(h))];
        S = sum(Y.^2,1)'; % displacement of the point due to its own unit force
        h_free = h - Compliance*F_old + G_bc*u_bc;

        if any(h_free < 0)
            % Least-distance problem, solved via nonnegative least squares (Lawson & Hanson)
            a = 1./sqrt(S); % scaling of the points 
            b = max(-h_free.*a); % scaling of the gaps
            E = [Y.*a'; -(h_free.*a/b)'];
            f = [zeros(size(Y,1),1); 1];

            z = lsqnonneg(E,f);
            rest = f(end) - E(end,:)*z;

            F = a.*z*(b/rest); % contact forces
            u_bc = u_bc + d.*(R\(Y(1:numel(u_bc),:)*F));
        end

        missing = F_old - max(0,F_old - h./S);
    end


function K = ScaleMatrix(K,d)

    K = d.*K.*d';
    K = (K + K')/2; % symmetric part


function Kg = GeometricStiffness(Bodies,Settings,Active,F)

    Pairs = ContactPairs(Bodies);

    offset = zeros(1,numel(Bodies) + 1);
    for ii = 1:numel(Bodies)
        offset(ii+1) = offset(ii) + Bodies{ii}.TotalDofs;
    end

    Kg = zeros(offset(end));
    Force = zeros(size(Active));
    Force(Active) = F;

    counter = 0;
    for ii = 1:size(Pairs,1) % loop over all contact pairs
        Slave = Bodies{Pairs(ii,1)};
        Master = Bodies{Pairs(ii,2)};

        nPoints = size(Slave.IsoData,1);
        PointIds = find(Active(counter + (1:nPoints)));

        if ~isempty(PointIds)
            ids = counter + PointIds;
            [~,~,Kg_loc] = FacetGaps(Slave,Master,PointIds,Settings.Faces(ids),Force(ids));

            DOFs = [offset(Pairs(ii,1)) + (1:Slave.TotalDofs), offset(Pairs(ii,2)) + (1:Master.TotalDofs)];
            Kg(DOFs,DOFs) = Kg(DOFs,DOFs) + Kg_loc;
        end

        counter = counter + nPoints;
    end
