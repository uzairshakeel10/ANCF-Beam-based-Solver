function [PointsToProject,isoData,pointSelected,pointNormals,mask] = SelectingProjectedPoints_Casadi(BodyToProject, Body, tol)
% CasADi version of SelectingProjectedPoints.
% BodyToProject.q and Body.q are CasADi SX vectors.
%
% Differences to the numeric version: the point set can not be reduced
% (its size would depend on q), so ALL surface points are returned and
% pointSelected (0/1 SX, nPts x 1) flags the points that belong to at least
% one selected face. Rows of isoData therefore always match PointsToProject.

    import casadi.*

    PointsToProject = BodyToProject.SurfacePointsFunction(BodyToProject.q);   % nPts x 3 SX
    isoData = BodyToProject.IsoData;
    facesToProject = BodyToProject.BodyFaces;
    nPts = size(PointsToProject,1);
    nF = size(facesToProject,1);

    % Nodes of the target body
    q = Body.q;
    DofID = feval(Body.xlocFunction, Body.DofsAtNode, 1:Body.NodeNumber, 1:3);
    Nodes = reshape(q(DofID),3,[]).';                                         % nNodes x 3 SX

    [face_mean_projected, face_normals_projected] = getFaceCenterAndNormals_Casadi(facesToProject, PointsToProject);

    % Closest node to each face center (symbolic knnsearch)
    [Wnode, Distance2] = ArgMinOneHot_Casadi(SquaredDistances_Casadi(face_mean_projected, Nodes));
    ClosestNodesFace = Wnode * Nodes;

    face_normals_projected = -face_normals_projected;
    dirFace = ClosestNodesFace - face_mean_projected;

    % Contact distance condition for faces
    cond  = Distance2 < Body.NodeSphere^2;
    cond2 = sum2(dirFace .* face_normals_projected) > tol;
    mask  = cond .* cond2;                                                    % nF x 1 (0/1)

    % Point-face incidence matrix (nPts x nF)
    nv = size(facesToProject,2);
    Inc = sparse(facesToProject(:), repmat((1:nF).',nv,1), 1, nPts, nF);
    Inc = DM(double(Inc > 0));

    % Sum of the selected face normals at each point
    pointNormals  = Inc * (repmat(mask,1,3) .* face_normals_projected);
    pointSelected = (Inc * mask) > 0;

    % Normalize point normals
    normalLength = sqrt(sum2(pointNormals.^2));
    pointNormals = pointNormals ./ repmat(fmax(normalLength, eps),1,3);
end
