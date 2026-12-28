function D = SquaredDistances_Casadi(Q, C)

    nQ = size(Q,1);
    nC = size(C,1);

    D = 0;
    for k = 1:size(Q,2)
        diffk = repmat(Q(:,k),1,nC) - repmat(C(:,k).',nQ,1);
        D = D + diffk.^2;
    end
