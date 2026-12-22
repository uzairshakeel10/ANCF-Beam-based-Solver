function Pairs = ContactPairs(Bodies)
% Contact pairs [slave master] of the bodies (cell array). Two bodies follow
% their ContactRole, three bodies use the pairs of Newton_full_3Bodies.

    switch numel(Bodies)
        case 2
            if Bodies{1}.ContactRole == "slave" && Bodies{2}.ContactRole == "master"
                Pairs = [1 2];
            elseif Bodies{1}.ContactRole == "master" && Bodies{2}.ContactRole == "slave"
                Pairs = [2 1];
            else
                error("Multiplier-based contact needs one ""slave"" and one ""master"" body.");
            end
        case 3
            Pairs = [1 2; 3 2; 1 3];
        otherwise
            error("Multiplier-based contact is implemented for two or three bodies.");
    end
end
