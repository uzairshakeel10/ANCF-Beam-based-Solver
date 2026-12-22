function [Fc, Gap] = ContactForce_Casadi(Body1,Body2,Settings, ContactType)
% CasADi version of ContactForce. Body1.q, Body2.q (and .u) are SX.
% Settings: see ContactSlaveMaster_Casadi (Penalty, Smoothing, Smooth).
% Gap fields are SX: Total, Maximum, Points (n x 4), Active (n x 1).
% Settings.Mapped = true: per-point function mapped over the points
% (ContactSlaveMaster_CasadiMapped, q/u are MX), otherwise one SX graph.

    if isfield(Settings,'Mapped') && Settings.Mapped
        SlaveMaster = @ContactSlaveMaster_CasadiMapped;
    else
        SlaveMaster = @ContactSlaveMaster_Casadi;
    end

    if (Body1.ContactRole == "slave") && (Body2.ContactRole == "master")

        [Fc1, Fc2, Gap] = SlaveMaster(Body1, Body2, Settings, ContactType);

    elseif (Body1.ContactRole == "master") && (Body2.ContactRole == "slave")

        [Fc2, Fc1, Gap] = SlaveMaster(Body2, Body1, Settings, ContactType);

    elseif (Body1.ContactRole == "master") && (Body2.ContactRole == "master")

        % Projection of Body2 on Body1
        [Fc2_1, Fc1_1, Gap1] = SlaveMaster(Body2, Body1, Settings, ContactType);

        % Projection of Body1 on Body2
        [Fc1_2, Fc2_2, Gap2] = SlaveMaster(Body1, Body2, Settings, ContactType);

        Fc1 = 0.5 * (Fc1_1 + Fc1_2);
        Fc2 = 0.5 * (Fc2_1 + Fc2_2);
        Gap.Total      = 0.5 * (Gap1.Total + Gap2.Total);
        Gap.Maximum    = fmax(Gap1.Maximum, Gap2.Maximum);
        Gap.Area       = NaN;
        Gap.Points     = [Gap1.Points; Gap2.Points];
        Gap.Active     = [Gap1.Active; Gap2.Active];

    else
        error('****** Unkown case of contact roles ******')
    end

    Fc = [Fc1; Fc2];
end
