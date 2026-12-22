clc,clear,close all;
format long
addpath(genpath(pwd));
cleaningAfter = false;
Body1.Name = "Body1";
Body2.Name = "Body2";
Body3.Name = "Body3";
% ########### Problem data ################################################
% ANCF Beam: 3243, 3333, 3343, 3353, 3363, 34X3 (34103)
Body1 = DefineElement(Body1,"Beam","ANCF",3333,"None");  
Body2 = DefineElement(Body2,"Beam","ANCF",3333,"None");  
Body3 = DefineElement(Body3,"Beam","ANCF",3333,"None"); 
% Geometry
Body1 = Geometry(Body1,"ten_Sol_3","Poigen", "Gauss");  % Cross Sections: Rectangular, Oval, C, Tendon
Body2 = Geometry(Body2,"ten_MG_3","Poigen", "Gauss");  % Itegration Scheme: Poigen, Standard
Body3 = Geometry(Body3,"ten_LG_3","Poigen", "Gauss");  % Itegration Scheme: Poigen, Standard
% Material models: GOH (GOH), Neo-Hookean (Neo), 2- and 5- constant Mooney-Rivlin (Mooney2, Mooney5),  Kirhhoff-Saint-Venant (KS).
Body1 = Materials(Body1,"Neo", "optimized_SEE"); 
Body2 = Materials(Body2,"Neo", "optimized_SEE"); 
Body3 = Materials(Body3,'Neo', "optimized_SEE");
% ########### Set Bodies positions ########################################
% Shift of Body1
Body1.Shift.X = 0;
Body1.Shift.Y = Body1.CSCenterY;
Body1.Shift.Z = Body1.CSCenterZ;

Body2.Shift.X = 0;
Body2.Shift.Y = Body2.CSCenterY;
Body2.Shift.Z = Body2.CSCenterZ;

Body3.Shift.X = 0;
Body3.Shift.Y = Body3.CSCenterY;
Body3.Shift.Z = Body3.CSCenterZ;

% ########## Create FE Models #############################################
ElementNumber1 = 1;
Surfaces = "rectangulars"; % options: triangles, rectangulars
Body1 = CreateFEM(Body1,ElementNumber1,Surfaces);
ElementNumber2 = 1;
Body2 = CreateFEM(Body2,ElementNumber2,Surfaces);
ElementNumber3 = 1;
Body3 = CreateFEM(Body3,ElementNumber3,Surfaces);

% ########## Calculation adjustments ######################################
ContactFiniteDiference = "Casadi";  % contact derivatives: "Matlab", "Matlab_automatic", "Casadi" (also selects AddTensors_Casadi)
Body1.FiniteDiference= "Casadi"; % Calculation of FD: Matlab, AceGen
Body1.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
Body1.DeformationType = "Finite"; % Deformation type: Finite, Small
Body1 = AddTensors(Body1,ContactFiniteDiference);

Body2.FiniteDiference= "Casadi"; % Calculation of FD: Matlab, AceGen
Body2.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
Body2.DeformationType = "Finite"; % Deformation type: Finite, Small
Body2 = AddTensors(Body2,ContactFiniteDiference);

Body3.FiniteDiference= "Casadi"; % Calculation of FD: Matlab, AceGen
Body3.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
Body3.DeformationType = "Finite"; % Deformation type: Finite, Small
Body3 = AddTensors(Body3,ContactFiniteDiference);

% ########## Boundary Conditions ##########################################
Force = 1e3;
% Body1 
% Force (applied locally, shift and curvature are accounted automaticaly) 
Force1.Maginutude.X =  Force;  % Elongation
Force1.Position.X = Body1.Length.X;  % Elongation

% Boundaries (applied locally, shift and curvature are accounted automaticaly)
Boundary1.Position = [];
Boundary1.Type = "reduced"; % there are s1everal types: full, reduced, positions, none

% Body2
Force2.Maginutude.X = Force;  % Elongation
Force2.Position.X = Body2.Length.X;  % Elongation

% Boundaries
Boundary2.Position = [];
Boundary2.Type = "reduced"; % there are several types: full, reduced, positions, none

% Body3
Force3.Maginutude.X = Force;  % Elongation
Force3.Position.X = Body3.Length.X;  % Elongation

% Boundaries
Boundary3.Position = [];
Boundary3.Type = "reduced"; % there are several types: full, reduced, positions, none

% ########## Contact characteristics ######################################
ContactType = "None"; % Options: "None", "Penalty", "NitscheLin"...
ContactVariable.Penalty = 1e1;      % penalty parameter (runtime input, no CasADi rebuild)
ContactVariable.Smoothing = 1e-5;   % [m] width of the smoothed penalty ramp (Casadi only); 0 = hard penalty
Body1.ContactRole = "slave"; % Options: "master", "slave"
Body2.ContactRole = "master";
Body3.ContactRole = "master";

% ######################## Solving ######################################## 
steps = 1;  % sub-loading steps
titertot=0;  
Re=10^(-4);                   % Stopping criterion for residual
imax=40;                      % Maximum number of iterations for Newton's method
backtrack = true;              % Keep the best state found across step sizes

if backtrack
    lambdaList = [1.0, 0.5, 0.25, 0.125];
else
    lambdaList = 1;
end

Body1 = CreateBC(Body1, Force1, Boundary1); % Application of Boundary conditions
Body2 = CreateBC(Body2, Force2, Boundary2); % Application of Boundary conditions
Body3 = CreateBC(Body3, Force3, Boundary3); % Application of Boundary conditions
% profile on -historysize 2e9   % 20 million calls
%START NEWTON'S METHOD   
for i=1:steps
    LoadingStyle = "linear";
    Body1 = SubLoading(Body1, i, steps, LoadingStyle); 
    Body2 = SubLoading(Body2, i, steps, LoadingStyle); 
    Body3 = SubLoading(Body3, i, steps, LoadingStyle); 
 
    Fext1 = Body1.Fext;
    Fext2 = Body2.Fext;
    Fext3 = Body3.Fext;

    Fext = [Fext1; Fext2; Fext3];
    for lambda = lambdaList
        if lambda < 1
            fprintf("!!! Starting backtrack for lambda = %f !!!! \n",lambda)
        end

        for ii=1:imax
            tic;
            [u_bc,deltaf,Gap,GapMax] = Newton_full_3Bodies(ii,Body1,Body2,Body3, ...
                ContactType,ContactVariable,ContactFiniteDiference,Fext);
            % [u_bc,deltaf,Gap] = Newton_Broyden_3Bodies(ii,Body1,Body2,Body3, ...
            %     ContactType,ContactVariable,ContactFiniteDiference,Fext);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Separation
            Body1.u(Body1.bc) = Body1.u(Body1.bc) + lambda*u_bc(1:Body1.ndof);
            Body2.u(Body2.bc) = Body2.u(Body2.bc) + lambda*u_bc(Body1.ndof + 1:Body1.ndof + Body2.ndof);
            Body3.u(Body3.bc) = Body3.u(Body3.bc) + lambda*u_bc(Body1.ndof + Body2.ndof + 1:end);
        
            Body1.q(Body1.bc) = Body1.q(Body1.bc) + lambda*u_bc(1:Body1.ndof);
            Body2.q(Body2.bc) = Body2.q(Body2.bc) + lambda*u_bc(Body1.ndof + 1:Body1.ndof + Body2.ndof);
            Body3.q(Body3.bc) = Body3.q(Body3.bc) + lambda*u_bc(Body1.ndof + Body2.ndof + 1:end);

            titer=toc;
            titertot=titertot+titer;

            if printStatus(deltaf, u_bc, Re, i, ii, imax, steps, titertot, Gap)
                break;
            end

            [Body1,Body2,Body3,Gap] = BestStepThreeBodies(backtrack,lambda,Gap, ...
                Body1,Body2,Body3,deltaf,ii,imax,~isnan(sum(deltaf)));
        end

        if ii < imax
            break;
        end
    end
   
    Body1 = SaveResults(Body1,i,"last"); % options: "all", "last", each by (number) 
    Body2 = SaveResults(Body2,i,"last");
    Body3 = SaveResults(Body3,i,"last");
end    

% POST PROCESSING ###############################################
hold on
axis equal
xlabel('\it{X}','FontName','Times New Roman','FontSize',[20])
ylabel('\it{Y}','FontName','Times New Roman','FontSize',[20]),
zlabel('Z [m]','FontName','Times New Roman','FontSize',[20]);
visualization(Body1,Body1.q,'cyan',true);
visualization(Body2,Body2.q,'red',true);
visualization(Body3,Body3.q,'blue',true);

PostProcessing(Body1,false,false) 
PostProcessing(Body2,false,false) 
PostProcessing(Body3,false,false)

CleanTemp(Body1, cleaningAfter)
CleanTemp(Body2, cleaningAfter)
CleanTemp(Body3, cleaningAfter)
