function [g,G,Kg] = FacetGaps(Slave,Master,PointIds,Faces,Lambda)

    nPoints = numel(PointIds);
    TotalDofs1 = Slave.TotalDofs;
    TotalDofs2 = Master.TotalDofs;
    TotalDofs = TotalDofs1 + TotalDofs2;

    faceNodes = Master.BodyFaces(Faces,:);
    nEdges = size(faceNodes,2);

    % Surface points are linear in DOFs: SurfacePoints = SurfaceShape * q
    SurfaceShape1 = BuildBeamSurfaceMatrixLocal(Slave);  
    SurfaceShape2 = BuildBeamSurfaceMatrixLocal(Master);

    % Corners of the faces and their center
    Corner = cell(1,nEdges);
    Center = zeros(3*nPoints,TotalDofs2);
    for k = 1:nEdges
        Corner{k} = full(SurfaceShape2(PointRows(faceNodes(:,k)),:));
        Center = Center + Corner{k}/nEdges;
    end

    if nEdges == 4 % diagonals of the rectangular
        a_shape = Corner{3} - Corner{1};
        b_shape = Corner{4} - Corner{2};
    else           % edges of the triangle
        a_shape = Corner{2} - Corner{1};
        b_shape = Corner{3} - Corner{1};
    end

    % Derivatives of p, a, b by [Slave.q; Master.q]
    P = [full(SurfaceShape1(PointRows(PointIds),:)) -Center];
    A = [zeros(3*nPoints,TotalDofs1) a_shape];
    B = [zeros(3*nPoints,TotalDofs1) b_shape];

    q = [full(Slave.q(:)); full(Master.q(:))];
    p = reshape(P*q,3,nPoints); % from the face center to the point
    a = reshape(A*q,3,nPoints);
    b = reshape(B*q,3,nPoints);

    % Gap and its first derivative
    [g,dg_dp,dg_da,dg_db] = PlaneGap(p,a,b);
    g = g(:);

    G = zeros(nPoints,TotalDofs);
    for i = 1:nPoints
        ind = 3*(i-1) + (1:3);
        G(i,:) = dg_dp(:,i)'*P(ind,:) + dg_da(:,i)'*A(ind,:) + dg_db(:,i)'*B(ind,:);
    end

    if nargout > 2 % second derivative, sum of Lambda * d2g/dq2

        h = 1e-30; % complex step, there is no subtraction error
        H = zeros(9,9,nPoints);
        x = [p; a; b];

        for k = 1:9
            xh = x;
            xh(k,:) = xh(k,:) + 1i*h; % variation of the variable
            [~,dg_dp,dg_da,dg_db] = PlaneGap(xh(1:3,:),xh(4:6,:),xh(7:9,:));
            H(:,k,:) = reshape(imag([dg_dp; dg_da; dg_db])/h,9,1,nPoints);
        end

        Kg = zeros(TotalDofs);
        for i = 1:nPoints
            ind = 3*(i-1) + (1:3);
            T = [P(ind,:); A(ind,:); B(ind,:)];
            Kg = Kg + Lambda(i)*(T'*H(:,:,i)*T);
        end
    end


function rows = PointRows(ids) % rows of the points' coordinates in the surface matrix

    rows = reshape(3*(ids(:)'-1) + (1:3)',[],1);


function [g,dg_dp,dg_da,dg_db] = PlaneGap(p,a,b) % without abs and ', they don't work with a complex step

    c = -CrossProduct(a,b);
    len = sqrt(sum(c.*c,1));
    n = c./len; % normal outward
    g = sum(n.*p,1);

    dg_dc = (p - g.*n)./len; 

    dg_dp = n;
    dg_da = -CrossProduct(b,dg_dc);
    dg_db = -CrossProduct(dg_dc,a);


function c = CrossProduct(a,b)

    c = [a(2,:).*b(3,:) - a(3,:).*b(2,:);
         a(3,:).*b(1,:) - a(1,:).*b(3,:);
         a(1,:).*b(2,:) - a(2,:).*b(1,:)];
