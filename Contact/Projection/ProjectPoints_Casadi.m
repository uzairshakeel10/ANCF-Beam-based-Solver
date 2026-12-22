function [distances,project_pts,Wface,projected_normals,ElemWeights,inside,d_plane] = ProjectPoints_Casadi(Body,Points)
% CasADi version of ProjectPoints + Point2QuadMesh_opt / fastPoint2TriMesh_opt.
%   Body.q : SX
%   Points : nQ x 3 SX
% Outputs (all SX):
%   distances         nQ x 1 signed distance (negative = penetration)
%   project_pts       nQ x 3 projected points
%   Wface             nQ x nF one-hot of the projected (nearest) face
%   projected_normals nQ x 3 outward normal of the projected face
%   ElemWeights       nQ x nElem one-hot of the element owning the projected face
%   inside            nQ x 1 (0/1) penetration flag (= ~outside)
%   d_plane           nQ x 1 signed distance to the plane of the projected
%                     face (= distances when the projection is inside the
%                     face; continuous in q for a given face, unlike the
%                     edge distance whose sign jumps when the point crosses
%                     the face plane beside the face)

    faces = Body.BodyFaces;
    faceElem = Body.BodyFacesElements;
    nF = size(faces,1);
    nv = size(faces,2);
    nQ = size(Points,1);

    nodes = Body.SurfacePointsFunction(Body.q);
    [face_mean_nodes, face_normals] = getFaceCenterAndNormals_Casadi(faces, nodes);
    n_out = -face_normals;   % outward normals

    % --- Nearest face by face center (symbolic knnsearch) ---
    Wface = ArgMinOneHot_Casadi(SquaredDistances_Casadi(Points, face_mean_nodes));

    A = Wface * nodes(faces(:,1),:);
    B = Wface * nodes(faces(:,2),:);
    C = Wface * nodes(faces(:,3),:);
    n = Wface * n_out;

    % --- Projection to the plane of the face ---
    d_plane = sum2((Points - A) .* n);
    proj = Points - repmat(d_plane,1,3) .* n;

    if nv == 4
        D = Wface * nodes(faces(:,4),:);
        insideFace = fmax(PointInTriangle(proj,A,B,C), PointInTriangle(proj,A,C,D));
        edges = {A,B; B,C; C,D; D,A};
    else
        insideFace = PointInTriangle(proj,A,B,C);
        edges = {A,B; B,C; C,A};
    end

    % --- Edge projections for points whose projection lies outside the face ---
    [Qmin, d2min] = ProjToSeg(edges{1,1}, edges{1,2}, proj);
    for k = 2:size(edges,1)
        [Qk, d2k] = ProjToSeg(edges{k,1}, edges{k,2}, proj);
        better = repmat(d2k < d2min,1,3);
        Qmin  = if_else(better, Qk, Qmin);
        d2min = fmin(d2k, d2min);
    end
    proj = if_else(repmat(insideFace,1,3), proj, Qmin);

    % --- Signed distances ---
    sgn = sign(d_plane);
    outside = sgn >= 0;
    inside = 1 - outside;
    % Projection inside the face: the distance is the plane distance itself
    % (avoids the infinite derivative of sqrt at 0 for touching points).
    % Edge projection: Euclidean distance, sqrt guarded at 0.
    distEdge  = sqrt(fmax(sum2((Points - proj).^2), eps^2)) .* sgn;
    distances = if_else(insideFace, d_plane, distEdge);

    project_pts = proj;
    projected_normals = n;

    nElem = max(faceElem);
    FaceElemOneHot = full(sparse(1:nF, faceElem, 1, nF, nElem));
    ElemWeights = Wface * FaceElemOneHot;
end

function inside = PointInTriangle(proj,A,B,C)
    e1 = B - A;
    e2 = C - A;
    v2 = proj - A;

    dot11 = sum2(e1.*e1);
    dot22 = sum2(e2.*e2);
    dot12 = sum2(e1.*e2);
    dot1p = sum2(e1.*v2);
    dot2p = sum2(e2.*v2);

    denom = dot11 .* dot22 - dot12 .* dot12;
    degenerate = denom <= eps * fmax(1, denom);
    invDen = if_else(degenerate, 0, 1 ./ denom);

    u = ( dot22 .* dot1p - dot12 .* dot2p) .* invDen;
    v = (-dot12 .* dot1p + dot11 .* dot2p) .* invDen;

    inside = (1 - degenerate) .* (u >= 0) .* (v >= 0) .* (u + v <= 1);
end

function [Q, d2] = ProjToSeg(X, Y, P)
    V  = Y - X;
    VV = sum2(V.*V);
    t  = if_else(VV > 0, sum2((P - X).*V) ./ VV, 0);
    t  = fmax(0, fmin(1, t));
    Q  = X + repmat(t,1,3) .* V;
    delt = P - Q;
    d2 = sum2(delt.*delt);
end
