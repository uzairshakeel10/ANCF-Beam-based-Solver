function Settings = LagrangeSettings(ContactVariable,Bodies)
% Settings and state of the multiplier-based contact types. ContactVariable:
%   numeric : penalty parameter
%   struct  : .Penalty        Lagrange:          not used
%                             PerturbedLagrange: compliance of the constraint is 1/Penalty
%                             AugmentedLagrange: penalty of the inner problem
%             .Equality       false (default): unilateral contact, gap >= 0 and force >= 0
%                             true:            gap = 0, the surfaces can slide but neither
%                                              penetrate nor separate (force of any sign)
%             .TieDistance    Equality: points with an initial |gap| below it are tied,
%                             default 0.05 * smallest cross-section size
%             .InitialGap     "close" (default): the gap is the distance of the surfaces, initial
%                                                penetration is pushed out in the first step
%                             "keep":            the starting geometry counts as stress-free: the
%                                                initial gap of the tied points (Equality), or
%                                                the initial penetration, is taken as zero
%             .RankTolerance  Equality: combinations of tied points that are this much stiffer
%                             than the softest one are not enforced, default 1e-6. A smaller
%                             value enforces the gap in more detail, but locks the bodies
%             .GapTolerance   AugmentedLagrange: allowed gap [m], default 1e-6 * smallest
%                             cross-section size
%             .OuterTolerance AugmentedLagrange: relative change of the multipliers, default 1e-3
% State, one entry per surface point of the slave, pair after pair (ContactPairs):
%             .Lambda         multipliers = contact forces, > 0 in compression
%             .Force          AugmentedLagrange: contact forces of the inner problem
%             .Faces          master face of the point, see ContactConstraints
%             .Tied           Equality: tied points, chosen in the first call
%             .Combinations   Equality: enforced combinations of the tied points
%             .Offset         gap that counts as zero, set in the first call

    if isstruct(ContactVariable)
        Settings = ContactVariable;
    else
        Settings = struct('Penalty',ContactVariable);
    end

    Pairs = ContactPairs(Bodies);
    nPoints = 0;
    for k = 1:size(Pairs,1)
        nPoints = nPoints + size(Bodies{Pairs(k,1)}.IsoData,1);
    end

    CrossSize = min(cellfun(@(Body) min(Body.Length.Y,Body.Length.Z), Bodies));
    Defaults = {'Equality',false; 'InitialGap',"close"; 'TieDistance',0.05*CrossSize; 'RankTolerance',1e-6; ...
                'GapTolerance',1e-6*CrossSize; 'OuterTolerance',1e-3; ...
                'Lambda',zeros(nPoints,1); 'Force',[]; 'Combinations',[]; 'Faces',zeros(nPoints,1)};

    for i = 1:size(Defaults,1)
        if ~isfield(Settings,Defaults{i,1})
            Settings.(Defaults{i,1}) = Defaults{i,2};
        end
    end

    if numel(Settings.Lambda) ~= nPoints
        error("ContactVariable.Lambda does not match the surface points of the slave bodies.");
    end

    if ~isfield(Settings,'Tied') || isempty(Settings.Tied)
        Settings.Tied = []; % all points are candidates in the call below
        Settings.Offset = zeros(nPoints,1);
        [g,~,~,~,Settings.Faces] = AllConstraints(Bodies,Settings,Settings.Lambda);
        if Settings.Equality
            Settings.Tied = abs(g) < Settings.TieDistance;
            if ~any(Settings.Tied)
                error("Equality contact: no surface points are closer than TieDistance = %g.", Settings.TieDistance);
            end
            fprintf('Equality contact: %d surface points are tied, initial gaps from %.3e to %.3e\n', ...
                nnz(Settings.Tied), min(g(Settings.Tied)), max(g(Settings.Tied)));
        else
            Settings.Tied = false(nPoints,1);
        end
        if Settings.InitialGap == "keep"
            if Settings.Equality
                Settings.Offset(Settings.Tied) = g(Settings.Tied);
            else
                Settings.Offset = min(g,0);
            end
        end
    end
end
