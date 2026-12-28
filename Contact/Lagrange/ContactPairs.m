function Pairs = ContactPairs(Bodies)

    % each row is [slave master]
    switch numel(Bodies)

        case 2 % according to the contact roles
            Body1 = Bodies{1};
            Body2 = Bodies{2};

            if (Body1.ContactRole == "slave") && (Body2.ContactRole == "master")
                Pairs = [1 2];

            elseif (Body1.ContactRole == "master") && (Body2.ContactRole == "slave")
                Pairs = [2 1];

            else
                error("Multiplier-based contact needs one ""slave"" and one ""master"" body.");
            end

        case 3 % same pairs as in Newton_full_3Bodies
            Pairs = [1 2; 
                     3 2; 
                     1 3];

        otherwise
            error("Multiplier-based contact is implemented for two or three bodies.");
    end
