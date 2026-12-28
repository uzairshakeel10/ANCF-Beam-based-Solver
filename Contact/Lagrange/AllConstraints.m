function [g,G,Active,Gap,Faces] = AllConstraints(Bodies,Settings,Lambda)

    Pairs = ContactPairs(Bodies);
    PairNumber = size(Pairs,1);
    
    % Position of the bodies' DOFs in the global system
    BodyNumber = numel(Bodies);
    offset = zeros(1,BodyNumber + 1);
    for ii = 1:BodyNumber
        offset(ii+1) = offset(ii) + Bodies{ii}.TotalDofs;
    end    
    TotalDofs = offset(end);

    g = []; 
    G = []; 
    Active = false(0,1); 
    Faces = [];

    Gap.Total = 0;
    Gap.Maximum = 0;
    Gap.Area = NaN;
    Gap.Points = zeros(0,4);
    Gap.PairMaximum = zeros(1,PairNumber);

    counter = 0;
    for ii = 1:PairNumber % loop over all contact pairs
        Slave = Bodies{Pairs(ii,1)};
        Master = Bodies{Pairs(ii,2)};

        nPoints = size(Slave.IsoData,1);
        ids = counter + (1:nPoints); % points of the current pair
        counter = counter + nPoints;

        % Points of the equality constraint
        Tied = [];
        if Settings.Equality && isfield(Settings,'Tied') && ~isempty(Settings.Tied)
            Tied = Settings.Tied(ids);
        end

        % Gap, which is counted as zero
        Offset = [];
        if isfield(Settings,'Offset') && ~isempty(Settings.Offset)
            Offset = Settings.Offset(ids);
        end

        [g_loc,G_loc,Active_loc,Gap_loc,Faces_loc] = ContactConstraints(Slave,Master,Lambda(ids),Settings.Faces(ids),Tied,Offset);

        DOFs_slave = offset(Pairs(ii,1)) + (1:Slave.TotalDofs);
        DOFs_master = offset(Pairs(ii,2)) + (1:Master.TotalDofs);

        % Assemblance
        G_extend = zeros(size(G_loc,1),TotalDofs);
        G_extend(:,[DOFs_slave DOFs_master]) = G_loc;

        g = [g; g_loc];
        G = [G; G_extend];
        Active = [Active; Active_loc];
        Faces = [Faces; Faces_loc];

        Gap.Total = Gap.Total + Gap_loc.Total;
        Gap.PairMaximum(ii) = Gap_loc.Maximum;
        if Gap_loc.Maximum > Gap.Maximum
            Gap.Maximum = Gap_loc.Maximum;
        end    
        Gap.Points = [Gap.Points; Gap_loc.Points];
    end
