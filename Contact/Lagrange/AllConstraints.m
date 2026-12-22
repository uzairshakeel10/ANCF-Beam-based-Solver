function [g,G,Active,Gap,Faces] = AllConstraints(Bodies,Settings,Lambda)
% ContactConstraints of all contact pairs, G refers to the DOFs of all bodies

    Pairs = ContactPairs(Bodies);
    Dofs = cellfun(@(Body) Body.TotalDofs, Bodies);
    offset = [0 cumsum(Dofs(:)')];

    g = []; G = []; Active = false(0,1); Faces = [];
    Gap = struct('Total',0,'Maximum',0,'Area',NaN,'Points',zeros(0,4),'PairMaximum',zeros(1,size(Pairs,1)));
    first = 0;

    for k = 1:size(Pairs,1)
        Slave = Bodies{Pairs(k,1)};
        Master = Bodies{Pairs(k,2)};
        ids = first + (1:size(Slave.IsoData,1));
        first = ids(end);

        if Settings.Equality && isfield(Settings,'Tied') && ~isempty(Settings.Tied)
            Tied = Settings.Tied(ids);
        else
            Tied = [];
        end

        Offset = [];
        if isfield(Settings,'Offset') && ~isempty(Settings.Offset)
            Offset = Settings.Offset(ids);
        end

        [gk,Gk,ActiveK,GapK,FacesK] = ContactConstraints(Slave,Master,Lambda(ids),Settings.Faces(ids),Tied,Offset);

        cols = [offset(Pairs(k,1)) + (1:Slave.TotalDofs), offset(Pairs(k,2)) + (1:Master.TotalDofs)];
        Gall = zeros(size(Gk,1),offset(end));
        Gall(:,cols) = Gk;

        g = [g; gk];
        G = [G; Gall];
        Active = [Active; ActiveK];
        Faces = [Faces; FacesK];
        Gap.Total = Gap.Total + GapK.Total;
        Gap.Maximum = max(Gap.Maximum,GapK.Maximum);
        Gap.PairMaximum(k) = GapK.Maximum;
        Gap.Points = [Gap.Points; GapK.Points];
    end
end
