function [g,G,Active,Gap,Faces] = ContactConstraints(Slave,Master,Lambda,Faces,Tied,Offset)
% Signed gaps between the slave surface points and the master surface, and
% their derivatives.
%   g      : gap of every slave surface point (> 0 apart, < 0 penetration,
%            Inf if the point has no counterpart on the master)
%   Active : points that can carry a contact force: all points with a
%            counterpart, or the points in Tied if they are given (equality)
%   G      : dg/dq of the active points, columns are [Slave.q; Master.q]
%   Gap    : same fields as Contact returns, Points also holds the
%            points with a contact force (Lambda). For tied points also the opening counts.
%   Faces  : master face of every slave point (0 = none). A point keeps its
%            face from the previous call until it is clearly beyond the edge,
%            otherwise it can jump between two faces in every iteration.
%            Tied points always keep their first face, also when they slide
%            beyond its edge: the surface is faceted, on the next face the gap
%            would jump and the solution would be lost.
%   Offset : gap that counts as zero for every slave point (optional), it is
%            subtracted from g
% The contact force acting on the bodies is Fc = G' * Lambda(Active).

    nPoints = size(Slave.IsoData,1);
    if nargin < 4 || isempty(Faces)
        Faces = zeros(nPoints,1);
    end
    Equality = nargin > 4 && ~isempty(Tied);
    EdgeTolerance = 0.1; % relative to the face size

    Slave.SurfacePoints  = full(Slave.SurfacePointsFunction(Slave.q));
    Master.SurfacePoints = full(Master.SurfacePointsFunction(Master.q));

    g = Inf(nPoints,1);
    Projected = NaN(nPoints,3);

    if Equality
        PointIds = find(Tied); % stay in the set, wherever they move
        Points = Slave.SurfacePoints(PointIds,:);
        mask = Tied;
    else
        [Points,~,mask,~,PointIds] = SelectingProjectedPoints(Slave, Master, 2*sqrt(eps));
    end

    NewFaces = zeros(nPoints,1);
    if any(mask)
        [~,proj,faces,normals] = ProjectPoints(Master,Points);

        held = find(Faces(PointIds) > 0);
        [projHeld,normalsHeld,beyond] = ProjectOnFace(Master,Points(held,:),Faces(PointIds(held)));
        keep = Equality | beyond <= EdgeTolerance;
        faces(held(keep)) = Faces(PointIds(held(keep)));
        proj(held(keep),:) = projHeld(keep,:);
        normals(held(keep),:) = normalsHeld(keep,:);

        delta = Points - proj;
        gPoints = sum(delta.*normals,2);

        % A point beside the face is clamped to its edge. It is kept only if
        % it is close to the edge, otherwise it doesn't face the master.
        faceNodes = Master.BodyFaces(faces,:);
        faceSize = vecnorm(Master.SurfacePoints(faceNodes(:,3),:) - Master.SurfacePoints(faceNodes(:,1),:),2,2);
        facing = Equality | vecnorm(delta - gPoints.*normals,2,2) <= EdgeTolerance*faceSize;

        ids = PointIds(facing);
        g(ids) = FacetGaps(Slave,Master,ids,faces(facing));
        Projected(ids,:) = proj(facing,:);
        NewFaces(ids) = faces(facing);
    end
    Faces = NewFaces;

    if nargin > 5 && ~isempty(Offset)
        g = g - Offset;
    end

    if Equality
        Active = Tied;
    else
        Active = isfinite(g);
    end

    activeIds = find(Active);
    G = zeros(0,Slave.TotalDofs + Master.TotalDofs);
    if ~isempty(activeIds)
        [~,G] = FacetGaps(Slave,Master,activeIds,Faces(activeIds));
    end

    % Reporting
    if Equality
        violation = abs(g);
        violation(~Tied) = 0;
    else
        violation = max(-g,0);
    end
    inContact = violation > 0 | Lambda ~= 0;
    Gap.Total = sum(violation);
    Gap.Maximum = max(violation);
    Gap.Area = NaN;
    Gap.Points = [Projected(inContact,:) violation(inContact)];
end

function [proj,normals,beyond] = ProjectOnFace(Master,Points,faces)
% Projection of the points on the planes of the given faces;
% beyond: how far the projection is outside of the face, relative to its size
    Nodes = Master.SurfacePoints;
    faceNodes = Master.BodyFaces(faces,:);
    nEdges = size(faceNodes,2);

    A = Nodes(faceNodes(:,1),:);
    C = Nodes(faceNodes(:,3),:);
    if nEdges == 4 % same plane as in FacetGaps
        D = Nodes(faceNodes(:,4),:);
        winding = cross(C-A,D-Nodes(faceNodes(:,2),:),2);
        centre = (A + Nodes(faceNodes(:,2),:) + C + D)/4;
    else
        winding = cross(Nodes(faceNodes(:,2),:)-A,C-A,2);
        centre = A;
    end
    winding = winding./vecnorm(winding,2,2);
    normals = -winding; % outward, as in ProjectPoints

    proj = Points - sum((Points-centre).*normals,2).*normals;

    beyond = -Inf(size(Points,1),1);
    for k = 1:nEdges
        X = Nodes(faceNodes(:,k),:);
        Y = Nodes(faceNodes(:,mod(k,nEdges)+1),:);
        out = cross(Y-X,winding,2);
        out = out./vecnorm(out,2,2);
        beyond = max(beyond,sum((proj-X).*out,2));
    end
    beyond = beyond./vecnorm(C-A,2,2);
end
