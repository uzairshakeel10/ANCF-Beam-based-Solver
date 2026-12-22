function D = SquaredDistances_Casadi(Q, C)
% Pairwise squared distances between rows of Q (nQ x 3) and rows of C (nC x 3).
% Works for SX and numeric inputs. D is nQ x nC.

    nQ = size(Q,1);
    nC = size(C,1);

    D = 0;
    for k = 1:size(Q,2)
        diffk = repmat(Q(:,k),1,nC) - repmat(C(:,k).',nQ,1);
        D = D + diffk.^2;
    end
end
