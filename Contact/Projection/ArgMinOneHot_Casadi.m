function [W, dmin] = ArgMinOneHot_Casadi(D)
% Symbolic (CasADi SX) row-wise argmin.
%   D    : nQ x nC matrix of (squared) distances
%   W    : nQ x nC one-hot matrix (1 at the first minimum of each row, 0 elsewhere)
%   dmin : nQ x 1 minimum value of each row
%
% Replaces knnsearch(...,'K',1) for symbolic data. Ties are resolved to the
% first column, like knnsearch / min. W is piecewise constant, so it does
% not contribute to derivatives.

    import casadi.*

    nQ = size(D,1);
    nC = size(D,2);

    dmin = D(:,1);
    for j = 2:nC
        dmin = fmin(dmin, D(:,j));
    end

    taken = SX.zeros(nQ,1);
    cols  = cell(1,nC);
    for j = 1:nC
        w = (D(:,j) <= dmin) .* (1 - taken);
        taken = taken + w;
        cols{j} = w;
    end
    W = horzcat(cols{:});
end
