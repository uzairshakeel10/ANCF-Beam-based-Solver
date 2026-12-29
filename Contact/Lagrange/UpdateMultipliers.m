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

    % Coulomb friction: the Newton loop is repeated until its friction fits to the contact forces
    if isfield(ContactVariable,'FrictionType') && ContactVariable.FrictionType == "Coulomb"

        Normal_old = ContactVariable.NormalForce;
        Load_old = ContactVariable.FrictionLoad;
        ContactVariable.NormalForce = max(ContactVariable.Lambda,0); % only compression gives friction
        delta = ContactVariable.NormalForce - Normal_old;
        [ContactVariable.FrictionLoad,ContactVariable.FrictionForces] = FrictionForce(Bodies,ContactVariable);

        % Convergence check
        change = norm(ContactVariable.FrictionLoad - Load_old)/max([norm(ContactVariable.FrictionLoad), ContactVariable.FrictionCoefficient, eps]); % normal forces far below 1 N are not important
        fprintf('Friction update: relative change of the friction %.3e, sum of the normal forces %.4g N\n', change, sum(ContactVariable.NormalForce));

        if change < ContactVariable.OuterTolerance
            ContactVariable.Relaxation = 1; % for the next loading step
            ContactVariable.NormalChange = [];
        else
            converged = false;
            delta_old = ContactVariable.NormalChange;
            if ~isempty(delta_old) && norm(delta - delta_old) > 0 % Aitken acceleration
                Relaxation = -ContactVariable.Relaxation * (delta_old'*(delta - delta_old))/norm(delta - delta_old)^2;
                ContactVariable.Relaxation = min(max(Relaxation,0.1),10);
            end
            ContactVariable.NormalChange = delta;
            ContactVariable.NormalForce = max(Normal_old + ContactVariable.Relaxation*delta,0);
            [ContactVariable.FrictionLoad,ContactVariable.FrictionForces] = FrictionForce(Bodies,ContactVariable);
        end
    end
