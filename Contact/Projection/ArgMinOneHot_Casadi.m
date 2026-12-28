function [W, dmin] = ArgMinOneHot_Casadi(D)

    % Symbolic knnsearch(...,'K',1): W has 1 at the first minimum of each row and 0 elsewhere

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
