function Settings = LagrangeSettings(ContactVariable,Bodies)

    if isstruct(ContactVariable)
        Settings = ContactVariable;
    else
        Settings.Penalty = ContactVariable; % not used by "Lagrange"
    end

    % Number of the slave points in all contact pairs
    Pairs = ContactPairs(Bodies);
    nPoints = 0;
    for ii = 1:size(Pairs,1)
        nPoints = nPoints + size(Bodies{Pairs(ii,1)}.IsoData,1);
    end

    % The smallest cross-section size
    CrossSize = Inf;
    for ii = 1:numel(Bodies)
        CrossSize = min([CrossSize, Bodies{ii}.Length.Y, Bodies{ii}.Length.Z]);
    end

    % ########## Options (if they are not given) ##############################
    if ~isfield(Settings,'Equality')
        Settings.Equality = false; % false: gap >= 0, true: gap = 0 (sliding only, force of any sign)
    end
    if ~isfield(Settings,'InitialGap')
        Settings.InitialGap = "close"; % Options: "close" (initial gap is closed in the first step), "keep" (initial gap counts as zero)
    end
    if ~isfield(Settings,'TieDistance')
        Settings.TieDistance = 0.05*CrossSize; % Equality: points with a smaller initial gap are tied
    end
    if ~isfield(Settings,'RankTolerance')
        Settings.RankTolerance = 1e-6; % Equality: smaller value enforces the gap in more detail, but locks the bodies
    end
    if ~isfield(Settings,'GapTolerance')
        Settings.GapTolerance = 1e-6*CrossSize; % AugmentedLagrange: allowed gap
    end
    if ~isfield(Settings,'OuterTolerance')
        Settings.OuterTolerance = 1e-3; % AugmentedLagrange: allowed relative change of the multipliers
    end

    % ########## State, kept between the iterations ###########################
    if ~isfield(Settings,'Lambda')
        Settings.Lambda = zeros(nPoints,1); % multipliers (contact forces), positive in compression
    end
    if ~isfield(Settings,'Force')
        Settings.Force = []; % AugmentedLagrange: contact forces of the inner problem
    end
    if ~isfield(Settings,'Combinations')
        Settings.Combinations = []; % Equality: enforced combinations of the tied points
    end
    if ~isfield(Settings,'Faces')
        Settings.Faces = zeros(nPoints,1); % master face of each point, 0 = none
    end

    if numel(Settings.Lambda) ~= nPoints
        error("ContactVariable.Lambda does not match the surface points of the slave bodies.");
    end

    % ########## Initial state (only in the first call) #######################
    if ~isfield(Settings,'Tied') || isempty(Settings.Tied)

        Settings.Tied = []; % all points are considered below
        Settings.Offset = zeros(nPoints,1); % gap, which is counted as zero
        [g,~,~,~,Settings.Faces] = AllConstraints(Bodies,Settings,Settings.Lambda);

        if Settings.Equality
            Tied = abs(g) < Settings.TieDistance;
            if ~any(Tied)
                error("Equality contact: no surface points are closer than TieDistance = %g.", Settings.TieDistance);
            end
            fprintf('Equality contact: %d surface points are tied, initial gaps from %.3e to %.3e\n', nnz(Tied), min(g(Tied)), max(g(Tied)));
        else
            Tied = false(nPoints,1);
        end
        Settings.Tied = Tied;

        if Settings.InitialGap == "keep"
            if Settings.Equality
                Settings.Offset(Tied) = g(Tied);
            else
                Settings.Offset = min(g,0); % only the initial penetration
            end
        end
    end
