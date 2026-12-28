function [g,G,Active,Gap,Faces] = ContactConstraints(Slave,Master,Lambda,Faces,Tied,Offset)

    nPoints = size(Slave.IsoData,1);

    if nargin < 4 || isempty(Faces) % faces from the previous iteration, 0 = none
        Faces = zeros(nPoints,1);
    end
    Equality = nargin > 4 && ~isempty(Tied);
    EdgeTolerance = 0.1; % relative to the face size

    % Collecting bodies' surface points
    Slave.SurfacePoints = full(Slave.SurfacePointsFunction(Slave.q));
    Master.SurfacePoints = full(Master.SurfacePointsFunction(Master.q));

    g = Inf(nPoints,1); % stays Inf, when the point doesn't face the master
    PointsProjected = NaN(nPoints,3);
    FacesNew = zeros(nPoints,1);

    if Equality % the same points all the time
        PointIds = find(Tied); 
        PointsToProject = Slave.SurfacePoints(PointIds,:);
        mask = Tied;
    else
        tol = 2*sqrt(eps);
        [PointsToProject,~,mask,~,PointIds] = SelectingProjectedPoints(Slave, Master, tol);
    end

    if any(mask) % contact distantly possible
        [~,project_pts,projected_faces,projected_normals] = ProjectPoints(Master,PointsToProject);

        % The point keeps its previous face until it is clearly beyond the edge, otherwise it can jump between two faces.
        % Tied points always keep the face: on the next one the gap would jump
        held = find(Faces(PointIds) > 0);
        [pts_held,normals_held,beyond] = ProjectOnFace(Master,PointsToProject(held,:),Faces(PointIds(held)));
        keep = Equality | beyond <= EdgeTolerance;

        projected_faces(held(keep)) = Faces(PointIds(held(keep)));
        project_pts(held(keep),:) = pts_held(keep,:);
        projected_normals(held(keep),:) = normals_held(keep,:);

        % Points beside the face are projected to its edge, only the close ones are taken
        dirPoint = PointsToProject - project_pts;
        distances = sum(dirPoint.*projected_normals,2);
        sideDistances = vecnorm(dirPoint - distances.*projected_normals,2,2);

        faceNodes = Master.BodyFaces(projected_faces,:);
        faceSize = vecnorm(Master.SurfacePoints(faceNodes(:,3),:) - Master.SurfacePoints(faceNodes(:,1),:),2,2);
        facing = Equality | sideDistances <= EdgeTolerance*faceSize;

        % Store the results
        ids = PointIds(facing);
        g(ids) = FacetGaps(Slave,Master,ids,projected_faces(facing));
        PointsProjected(ids,:) = project_pts(facing,:);
        FacesNew(ids) = projected_faces(facing);
    end
    Faces = FacesNew;

    if nargin > 5 && ~isempty(Offset) % gap, which is counted as zero
        g = g - Offset;
    end

    % Points, which can carry a contact force
    if Equality
        Active = Tied;
    else
        Active = isfinite(g);
    end

    % Derivative of the gap by [Slave.q; Master.q]
    ActiveIds = find(Active);
    G = zeros(0,Slave.TotalDofs + Master.TotalDofs);
    if ~isempty(ActiveIds)
        [~,G] = FacetGaps(Slave,Master,ActiveIds,Faces(ActiveIds));
    end

    % Gap for the report
    if Equality
        CurrentGap = abs(g); % opening is counted as well
        CurrentGap(~Tied) = 0;
    else
        CurrentGap = max(-g,0);
    end
    inContact = CurrentGap > 0 | Lambda ~= 0;

    Gap.Total = sum(CurrentGap);
    Gap.Maximum = max(CurrentGap);
    Gap.Area = NaN;
    Gap.Points = [PointsProjected(inContact,:) CurrentGap(inContact)];


function [project_pts,normals,beyond] = ProjectOnFace(Master,Points,faces)

    nodes = Master.SurfacePoints;
    faceNodes = Master.BodyFaces(faces,:);
    nEdges = size(faceNodes,2);

    A = nodes(faceNodes(:,1),:);
    B = nodes(faceNodes(:,2),:);
    C = nodes(faceNodes(:,3),:);

    if nEdges == 4 % the same plane as in FacetGaps
        D = nodes(faceNodes(:,4),:);
        normals_in = cross(C-A,D-B,2);
        center = (A + B + C + D)/4;
    else
        normals_in = cross(B-A,C-A,2);
        center = A;
    end
    normals_in = normals_in./vecnorm(normals_in,2,2);
    normals = -normals_in; % change normals to outward (as in ProjectPoints)

    % Projection to the plane of the face
    project_pts = Points - sum((Points-center).*normals,2).*normals;

    % How far the projection is outside of the face, relative to the face size
    beyond = -Inf(size(Points,1),1);
    for k = 1:nEdges
        X = nodes(faceNodes(:,k),:);
        Y = nodes(faceNodes(:,mod(k,nEdges)+1),:);
        dirEdge = cross(Y-X,normals_in,2); % outward from the edge
        dirEdge = dirEdge./vecnorm(dirEdge,2,2);
        beyond = max(beyond,sum((project_pts-X).*dirEdge,2));
    end
    beyond = beyond./vecnorm(C-A,2,2);
