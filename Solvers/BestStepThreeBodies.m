function [Body1,Body2,Body3,Gap] = BestStepThreeBodies(bestStep,lambda,Gap,Body1,Body2,Body3,deltaf,ii,imax,converged)

    if bestStep
        persistent deltaf_best Body1_best Body2_best Body3_best Gap_best iteration
        persistent deltaf_best_m1 Body1_best_m1 Body2_best_m1 Body3_best_m1 Gap_best_m1

        delta = norm(abs(deltaf));
        if lambda == 1 && ii == 1
            iteration = ii;
            deltaf_best = delta;
            Body1_best = Body1;
            Body2_best = Body2;
            Body3_best = Body3;
            Gap_best = Gap;
        elseif delta < deltaf_best
            deltaf_best = delta;
            Body1_best = Body1_best_m1;
            Body2_best = Body2_best_m1;
            Body3_best = Body3_best_m1;
            Gap_best = Gap;
            iteration = ii;

        end
        deltaf_best_m1 = delta;
        Body1_best_m1 = Body1;
        Body2_best_m1 = Body2;
        Body3_best_m1 = Body3;
        Gap_best_m1 = Gap;

        if ii == imax || ~converged
            Body1 = Body1_best;
            Body2 = Body2_best;
            Body3 = Body3_best;
            Gap = Gap_best;
            warning('Chosen solution at iteration %d: convergence %10.4f, total gap %10.7f', ...
                iteration-1,deltaf_best,Gap);
        end
    end
