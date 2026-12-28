function result = IsLagrangeContact(ContactType)

    % these contact types are solved by LagrangeStep instead of Contact
    result = any(string(ContactType) == ["Lagrange","PerturbedLagrange","AugmentedLagrange"]);
