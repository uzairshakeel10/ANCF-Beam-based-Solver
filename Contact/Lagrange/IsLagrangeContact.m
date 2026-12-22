function tf = IsLagrangeContact(ContactType)
% True for the multiplier-based contact types, which are solved by
% LagrangeStep (through Newton_full_2Bodies) instead of Contact.

    tf = any(string(ContactType) == ["Lagrange","PerturbedLagrange","AugmentedLagrange"]);
end
