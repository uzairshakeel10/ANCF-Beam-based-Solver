function [Kc,Fc,Gap] = Contact(Body1,Body2,ContactTypeName,ContactVariable,ContactFiniteDiference,CalculateStiffness)
% ContactVariable: penalty value, or a struct with .Penalty and (Casadi
% only) .Smoothing - see ContactForceCasadi.

    if nargin < 6 || isempty(CalculateStiffness) % some methods don't need to calculate stiffness matrix
        CalculateStiffness = true;
    end

    if ContactFiniteDiference ~= "Casadi"
        if isstruct(ContactVariable)
            % if isfield(ContactVariable,'Smoothing') && ContactVariable.Smoothing > 0
            %     error('The smoothed penalty is only implemented for ContactFiniteDiference = "Casadi".');
            % end
            ContactVariable = ContactVariable.Penalty;
        end
    end
    
    Fc = zeros(Body1.TotalDofs + Body2.TotalDofs,1);
    Kc = zeros(length(Fc));
    Gap.Total = NaN;
    Gap.Maximum= 0;
    Gap.Area = NaN;     
    Gap.Points = [];

    if ContactTypeName ~= "None" 
        %% TODO: add boxing to identify the necessity of the contact, for now we always consider its existence
        switch ContactTypeName
            
            case "Penalty"
                ContactType = @Penalty;
        
            case "Nitsche"
                ContactType = @Nitsche;
        
            case {"Lagrange","PerturbedLagrange","AugmentedLagrange"}
                error("Contact type '%s' is supported only by Newton_full_2Bodies and Newton_full_3Bodies.", ContactTypeName);

            otherwise
                error("Contact type '%s' is not implemented.", ContactTypeName);
        end
        
        % Collecting bodies' surface points        
        Body1.SurfacePoints = Body1.SurfacePointsFunction(Body1.q);       
        Body2.SurfacePoints = Body2.SurfacePointsFunction(Body2.q);

        switch ContactFiniteDiference
            case "Matlab"
                [Kc,Fc,Gap] = ContactForceMatlab(Body1,Body2,ContactType,ContactVariable,CalculateStiffness);

            case "Matlab_automatic"
                [Kc,Fc,Gap] = ContactForceMatlabAuto(Body1,Body2,ContactType,ContactVariable,CalculateStiffness);

            case "Casadi"
                [Kc,Fc,Gap] = ContactForceCasadi(Body1,Body2,ContactType,ContactVariable,CalculateStiffness);

            otherwise
                disp("Unknown finite difference scheme for the contact, switched to Matlab_automatic")
                [Kc,Fc,Gap] = ContactForceMatlabAuto(Body1,Body2,ContactType,ContactVariable,CalculateStiffness);          
        end    
    end      
    
    