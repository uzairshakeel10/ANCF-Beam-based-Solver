function [g,G,Kg] = FacetGaps(Slave,Master,PointIds,Faces,Lambda)
% Gap between slave surface points and the planes of the given master faces,
%   g = n * (point - centre of the face),
% with its exact derivatives. The plane of a quadrilateral face is given by its
% centre and its two diagonals. The surface points are linear in the DOFs, so
% g depends on [Slave.q; Master.q] only through a few points.
%   G  : dg/dq, columns are [Slave.q; Master.q]
%   Kg : sum of Lambda(i) * d2g(i)/dq2, only if Lambda is given
    m = numel(PointIds);
    nS = Slave.TotalDofs;
    nAll = nS + Master.TotalDofs;
    nodes = Master.BodyFaces(Faces,:);
    nEdges = size(nodes,2);

    MatS = BuildBeamSurfaceMatrixLocal(Slave);  % surface points = Mat * q
    MatM = BuildBeamSurfaceMatrixLocal(Master);

    % rows of the three coordinates of point k in the surface matrices
    rows = @(ids) reshape(3*(ids(:)'-1) + (1:3)',[],1);
    corner = cell(1,nEdges);
    for k = 1:nEdges
        corner{k} = full(MatM(rows(nodes(:,k)),:));
    end
    centre = zeros(3*m,Master.TotalDofs);
    for k = 1:nEdges
        centre = centre + corner{k}/nEdges;
    end
    if nEdges == 4
        diagonal1 = corner{3} - corner{1};
        diagonal2 = corner{4} - corner{2};
    else
        diagonal1 = corner{2} - corner{1};
        diagonal2 = corner{3} - corner{1};
    end

    % p = point - centre, a and b = diagonals, all linear in q
    P = [full(MatS(rows(PointIds),:)) -centre];
    A = [zeros(3*m,nS) diagonal1];
    B = [zeros(3*m,nS) diagonal2];
    q = [full(Slave.q(:)); full(Master.q(:))];
    p = reshape(P*q,3,m);
    a = reshape(A*q,3,m);
    b = reshape(B*q,3,m);

    [g,dp,da,db] = PlaneGap(p,a,b);
    g = g(:);

    G = zeros(m,nAll);
    for i = 1:m
        r = 3*(i-1) + (1:3);
        G(i,:) = dp(:,i)'*P(r,:) + da(:,i)'*A(r,:) + db(:,i)'*B(r,:);
    end

    if nargout > 2
        % second derivatives from a complex step, exact to machine precision
        step = 1e-30;
        H = zeros(9,9,m);
        x = [p; a; b];
        for k = 1:9
            y = x;
            y(k,:) = y(k,:) + 1i*step;
            [~,hp,ha,hb] = PlaneGap(y(1:3,:),y(4:6,:),y(7:9,:));
            H(:,k,:) = reshape(imag([hp; ha; hb])/step,9,1,m);
        end
        Kg = zeros(nAll);
        for i = 1:m
            r = 3*(i-1) + (1:3);
            T = [P(r,:); A(r,:); B(r,:)];
            Kg = Kg + Lambda(i)*(T'*H(:,:,i)*T);
        end
    end
end

function [g,dp,da,db] = PlaneGap(p,a,b)
% g = n.p with the outward normal n = -(a x b)/|a x b|, and its gradients.
% No conjugates or abs, so that it can be used with a complex step.
    c = -Cross(a,b);
    len = sqrt(sum(c.*c,1));
    n = c./len;
    g = sum(n.*p,1);
    dp = n;
    t = (p - g.*n)./len; % dg/dc
    da = -Cross(b,t);
    db = -Cross(t,a);
end

function c = Cross(a,b)
    c = [a(2,:).*b(3,:) - a(3,:).*b(2,:)
         a(3,:).*b(1,:) - a(1,:).*b(3,:)
         a(1,:).*b(2,:) - a(2,:).*b(1,:)];
end
