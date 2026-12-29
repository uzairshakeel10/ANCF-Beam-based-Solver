function [ContactVariable,converged] = UpdateMultipliers(Bodies,ContactType,ContactVariable)

    converged = true;

    if ~IsLagrangeContact(ContactType)
        return
    end

    if ContactType == "AugmentedLagrange"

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

    % Coulomb friction: the Newton loop is repeated until its normal forces are equal to the contact forces
    if isfield(ContactVariable,'FrictionType') && ContactVariable.FrictionType == "Coulomb"

        Normal_old = ContactVariable.NormalForce;
        Normal = max(ContactVariable.Lambda,0); % only compression gives friction
        delta = Normal - Normal_old;
        change = norm(delta)/max(1,norm(Normal));

        if ContactVariable.FrictionStart % the friction law was not used yet
            ContactVariable.FrictionStart = false;
            ContactVariable.Relaxation = 1;
            ContactVariable.NormalChange = [];
            converged = false;
        else
            delta_old = ContactVariable.NormalChange;
            if ~isempty(delta_old) && norm(delta - delta_old) > 0 % Aitken acceleration
                Relaxation = -ContactVariable.Relaxation * (delta_old'*(delta - delta_old))/norm(delta - delta_old)^2;
                ContactVariable.Relaxation = min(max(Relaxation,0.1),10);
            end
            ContactVariable.NormalChange = delta;
            converged = converged && change < ContactVariable.OuterTolerance;
        end

        ContactVariable.NormalForce = max(Normal_old + ContactVariable.Relaxation*delta,0);
        fprintf('Friction update: relative change of the normal forces %.3e, their sum %.4g N\n', change, sum(Normal));
    end
