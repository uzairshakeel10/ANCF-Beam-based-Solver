function [ContactVariable,converged] = UpdateMultipliers(Bodies,ContactType,ContactVariable)
% Outer loop of the augmented Lagrangian method, called after the Newton loop:
%   Lambda = max(0, Lambda - Penalty*g),  without max for the equality constraint
% Other contact types don't need the outer loop and are reported as converged.
% Bodies is a cell array, {Body1,Body2} or {Body1,Body2,Body3}.

    converged = true;
    if ContactType ~= "AugmentedLagrange"
        return
    end

    ContactVariable = LagrangeSettings(ContactVariable,Bodies);
    LambdaOld = ContactVariable.Lambda;
    [g,~,Active,Gap] = AllConstraints(Bodies,ContactVariable,LambdaOld);

    Lambda = zeros(size(LambdaOld));
    Lambda(Active) = LambdaOld(Active) - ContactVariable.Penalty*g(Active);
    if ContactVariable.Equality
        W = ContactVariable.Combinations; % only these are enforced, see LagrangeStep
        Lambda = W*(W'*Lambda);
    else
        Lambda = max(Lambda,0);
    end
    change = norm(Lambda - LambdaOld)/max(1,norm(Lambda));

    ContactVariable.Lambda = Lambda;
    converged = change < ContactVariable.OuterTolerance || Gap.Maximum < ContactVariable.GapTolerance;
    fprintf('Multiplier update: relative change %.3e, maximum gap error %.3e\n', change, Gap.Maximum);
end
