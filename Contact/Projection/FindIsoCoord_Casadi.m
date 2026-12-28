function Xi = FindIsoCoord_Casadi(Shape,nabla_by_xi,qk,Point,Xi0,nIter)

    % Fixed number of iterations, because a while-loop doesn't work with symbolic data

    if nargin < 6
        nIter = 10;
    end

    point = reshape(Point,3,1);
    Xi = reshape(Xi0,3,1);

    for it = 1:nIter
        r    = Shape(Xi(1),Xi(2),Xi(3)) * qk;
        F_xi = nabla_by_xi(qk,Xi(1),Xi(2),Xi(3));
        Xi   = Xi - solve(F_xi, r - point);
    end

    Xi = Xi.';
