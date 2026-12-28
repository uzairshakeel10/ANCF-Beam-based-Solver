function [ContactVariable,converged] = UpdateMultipliers(Bodies,ContactType,ContactVariable)

    converged = true;

    if ContactType == "AugmentedLagrange" % other contact types don't need the outer loop

        ContactVariable = LagrangeSettings(ContactVariable,Bodies);
        Lambda_old = ContactVariable.Lambda;
        [g,~,Active,Gap] = AllConstraints(Bodies,ContactVariable,Lambda_old);

        % Update of the multipliers
        Lambda = zeros(size(Lambda_old));
        Lambda(Active) = Lambda_old(Active) - ContactVariable.Penalty*g(Active);

        if ContactVariable.Equality
            W = ContactVariable.Combinations; % only these combinations are enforced (see LagrangeStep)
            Lambda = W*(W'*Lambda);
        else
            Lambda = max(Lambda,0); % only compression
        end

        % Convergence check
        change = norm(Lambda - Lambda_old)/max(1,norm(Lambda));
        converged = change < ContactVariable.OuterTolerance || Gap.Maximum < ContactVariable.GapTolerance;

        ContactVariable.Lambda = Lambda;
        fprintf('Multiplier update: relative change %.3e, maximum gap error %.3e\n', change, Gap.Maximum);
    end
