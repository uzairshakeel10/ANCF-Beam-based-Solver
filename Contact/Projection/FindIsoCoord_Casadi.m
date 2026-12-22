function Xi = FindIsoCoord_Casadi(Shape,nabla_by_xi,qk,Point,Xi0,nIter)
% CasADi version of FindIsoCoord.
% The while-loop (stopping on a numeric tolerance) can not be used with
% symbolic data, so a fixed number of Newton iterations is unrolled. With a
% good initial guess (Xi0) Newton converges quadratically, and the unrolled
% iterations also give the correct derivative dXi/dq.
%   qk    : element DOFs (SX)
%   Point : 1x3 or 3x1 point (SX)
%   Xi0   : 1x3 or 3x1 initial guess
%   Xi    : 1x3 iso-coordinates (SX)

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
end
