% Contact type: "Lagrange", gap = 0, sliding with or without friction (FrictionType)
addpath(genpath(pwd));
clear Body1 Body2 Body3 ContactVariable % nothing may be left from a previous run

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
    Body1 = Materials(Body1,"GOH", "optimized_SEE_sol_A0007"); 
    Body2 = Materials(Body2,"GOH", "optimized_SEE_MG_A0007"); 
    Body3 = Materials(Body3,'GOH', "optimized_SEE_LG_A0007");
    % ########### Set Bodies positions ########################################
    % Shift of Body1
    % Body1.Shift.X = 0;
    % Body1.Shift.Y = Body1.CSCenterY;
    % Body1.Shift.Z = Body1.CSCenterZ;
    % 
    % 
    % Body2.Shift.X = 0;
    % Body2.Shift.Y = Body2.CSCenterY;
    % Body2.Shift.Z = Body2.CSCenterZ;
    % 
    % 
    % Body3.Shift.X = 0;
    % Body3.Shift.Y = Body3.CSCenterY;
    % Body3.Shift.Z = Body3.CSCenterZ;
    Center1 = [Body1.CSCenterY, Body1.CSCenterZ];
    Center2 = [Body2.CSCenterY, Body2.CSCenterZ];
    Center3 = [Body3.CSCenterY, Body3.CSCenterZ];

    RelCenter1 = Center1 - Center2;
    RelCenter2 = [0, 0];
    RelCenter3 = Center3 - Center2;

    angle=30;
    % Body1.Twist.initial_rot = 0;
    % Body1.Twist.angle = angle; % in degrees
    % Body1.Twist.ro = 0;
    % 
    % Body2.Twist.initial_rot =  0;
    % Body2.Twist.angle = angle; % in degrees
    % Body2.Twist.ro =0;
    % 
    % Body3.Twist.initial_rot = 0;
    % Body3.Twist.angle = angle; % in degrees
    % Body3.Twist.ro = 0;


    Body1.Twist.initial_rot = atan2d(RelCenter1(2),RelCenter1(1));
    Body1.Twist.angle = angle; % in degrees
    Body1.Twist.ro = norm(Center2 - Center1);

    Body2.Twist.initial_rot =  atan2d(RelCenter2(2),RelCenter2(1));
    Body2.Twist.angle = angle; % in degrees
    Body2.Twist.ro =0;

    Body3.Twist.initial_rot = atan2d(RelCenter3(2),RelCenter3(1));
    Body3.Twist.angle = angle; % in degrees
    Body3.Twist.ro = norm(Center2 - Center3);
    
    % ########## Create FE Models #############################################
    ElementNumber1 = 1;
    Surfaces = "rectangulars"; % options: triangles, rectangulars
    Body1 = CreateFEM(Body1,ElementNumber1,Surfaces);
    % Body1.u=u1;
    % Body1.q=q1;
    ElementNumber2 = 1;
    Body2 = CreateFEM(Body2,ElementNumber2,Surfaces);
    % Body2.u=u2;
    % Body2.q=q2;
    ElementNumber3 = 1;
    Body3 = CreateFEM(Body3,ElementNumber3,Surfaces);
    % Body3.u=u3;
    % Body3.q=q3;
    
    % ########## Calculation adjustments ######################################
    ContactFiniteDiference = "Matlab_automatic"; % CasADi is not needed, this contact type has its own exact derivatives
    Body1.FiniteDiference= "AceGen"; % Calculation of FD: Matlab, AceGen
    Body1.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
    Body1.DeformationType = "Finite"; % Deformation type: Finite, Small
    Body1 = AddTensors(Body1, ContactFiniteDiference);
    
    Body2.FiniteDiference= "AceGen"; % Calculation of FD: Matlab, AceGen
    Body2.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
    Body2.DeformationType = "Finite"; % Deformation type: Finite, Small
    Body2 = AddTensors(Body2, ContactFiniteDiference);
    
    Body3.FiniteDiference= "AceGen"; % Calculation of FD: Matlab, AceGen
    Body3.SolutionBase = "Position"; % Solution-based calculation: Position, Displacement
    Body3.DeformationType = "Finite"; % Deformation type: Finite, Small
    Body3 = AddTensors(Body3, ContactFiniteDiference);
    
    % ########## Boundary Conditions ##########################################
    % Tendons are pulled with constant velocities along X, displacement = velocity * time
    Time = 1;              % [s]
    Velocity1.X = 0.003;   % [m/s]
    Velocity2.X = 0.002;
    Velocity3.X = 0.001;

    Force = 0; % Reaction forces are recovered from the constrained equilibrium residual
    Displacement1.Maginutude.X = Velocity1.X*Time;
    Displacement1.Maginutude.Y = 0;
    Displacement1.Maginutude.Z = 0;
    Displacement1.Position.X = Body1.Length.X;
    Displacement1.Position.Y = 0;
    Displacement1.Position.Z = 0;
    Force1.Maginutude.X = Force;
    Force1.Maginutude.Y = 0;
    Force1.Maginutude.Z = 0;
    Force1.Position.X = Body1.Length.X;
    Force1.Position.Y = 0;
    Force1.Position.Z = 0;
    
    % Boundaries (applied locally, shift and curvature are accounted automaticaly)
    Boundary1.Position.X = 0;
    Boundary1.Position.Y = 0;
    Boundary1.Position.Z = 0;
    Boundary1.Type = "reduced"; % there are s1everal types: full, reduced, positions, none
    
    % Body2
    Displacement2.Maginutude.X = Velocity2.X*Time;
    Displacement2.Maginutude.Y = 0;
    Displacement2.Maginutude.Z = 0;
    Displacement2.Position.X = Body2.Length.X;
    Displacement2.Position.Y = 0;
    Displacement2.Position.Z = 0;
    Force2.Maginutude.X = Force;
    Force2.Maginutude.Y = 0;
    Force2.Maginutude.Z = 0;
    Force2.Position.X = Body2.Length.X;
    Force2.Position.Y = 0;
    Force2.Position.Z = 0;
    
    % Boundaries
    Boundary2.Position.X = 0;
    Boundary2.Position.Y = 0;
    Boundary2.Position.Z = 0;
    Boundary2.Type = "reduced"; % there are several types: full, reduced, positions, none
    
    % Body3
    Displacement3.Maginutude.X = Velocity3.X*Time;
    Displacement3.Maginutude.Y = 0;
    Displacement3.Maginutude.Z = 0;
    Displacement3.Position.X = Body3.Length.X;
    Displacement3.Position.Y = 0;
    Displacement3.Position.Z = 0;
    Force3.Maginutude.X = Force;
    Force3.Maginutude.Y = 0;
    Force3.Maginutude.Z = 0;
    Force3.Position.X = Body3.Length.X;
    Force3.Position.Y = 0;
    Force3.Position.Z = 0;
    
    % Boundaries
    Boundary3.Position.X = 0;
    Boundary3.Position.Y = 0;
    Boundary3.Position.Z = 0;
    Boundary3.Type = "reduced"; % there are several types: full, reduced, positions, none
    
    % ########## Contact characteristics ######################################
    ContactType = "Lagrange";
    ContactVariable.Penalty = 1;            % not used by "Lagrange"
    ContactVariable.Equality = true;        % gap = 0
    ContactVariable.RankTolerance = 1e-6;   % smaller = gap enforced in more detail, but the tendons lock
    FrictionType = "Coulomb";               % Options: "None", "Coulomb"
    ContactVariable.FrictionType = FrictionType;
    ContactVariable.FrictionCoefficient = 0.1;   % arbitrary value
    ContactVariable.FrictionVelocity = 1e-5;     % [m/s] below this sliding velocity the friction fades out (smoothing)
    ContactVariable.InitialGap = "close";   % "keep" = the initial overlap of the facets (up to 0.05 mm) counts as zero gap
    Body1.ContactRole = "slave"; % Options: "master", "slave"
    Body2.ContactRole = "master";
    Body3.ContactRole = "master";
    
    % ######################## Solving ######################################## 
    steps = 10;  % sub-loading steps
    titertot=0;  
    Re=10^(-3);                   % Stopping criterion for residual
    imax=100;                     % Maximum number of iterations for Newton's method
    MaxCorrection = 0.01;         % Largest change of a DOF in one iteration (slopes: 0.01 is about 0.6 degrees)
    backtrack = true;              % Keep the best state found across step sizes
    
    lambdaList = 2.^(-(0:8*backtrack));

    
    Body1 = CreateAllBC(Body1, Force1, Displacement1, Boundary1);
    Body2 = CreateAllBC(Body2, Force2, Displacement2, Boundary2);
    Body3 = CreateAllBC(Body3, Force3, Displacement3, Boundary3);
    Body2bcIndGlobal = Body2.bcInd + Body1.TotalDofs;
    Body3bcIndGlobal = Body3.bcInd + Body1.TotalDofs + Body2.TotalDofs;
    bcInd = [Body1.bcInd Body2bcIndGlobal Body3bcIndGlobal];
    % profile on -historysize 2e9   % 20 million calls
    Loadstep_old = 0;
    %START NEWTON'S METHOD   
    for i=1:steps
        converged=false;
        LoadingStyle = "exponential";
        Body1 = SubLoadingDispl(Body1, i, steps, LoadingStyle);
        Body2 = SubLoadingDispl(Body2, i, steps, LoadingStyle);
        Body3 = SubLoadingDispl(Body3, i, steps, LoadingStyle);
        AppliedDisp = [Body1.applied_disp Body2.applied_disp Body3.applied_disp];

        % Duration and beginning of the loading step, for the sliding velocities
        ContactVariable.TimeStep = Time*(Body1.Loadstep - Loadstep_old);
        ContactVariable.q_start = {Body1.q,Body2.q,Body3.q};
        ContactVariable.FrictionStart = true;
        Loadstep_old = Body1.Loadstep;
     
        Fext1 = Body1.Fext;
        Fext2 = Body2.Fext;
        Fext3 = Body3.Fext;
    
        Fext = [Fext1; Fext2; Fext3];
        outer = 0;
        ContactConverged = false;
        while ~ContactConverged && outer < 100 % repeated only for the friction
            outer = outer + 1;

            for lambda = lambdaList
                if lambda < 1
                    fprintf("!!! Starting backtrack for lambda = %f !!!! \n",lambda)
                end
    
                for ii=1:imax
                    tic;
                    [u_bc,deltaf,Gap,GapMax,Reaction,ff_bc,ContactVariable] = Newton_full_3Bodies(ii,Body1,Body2,Body3, ...
                        ContactType,ContactVariable,ContactFiniteDiference,Fext,AppliedDisp,bcInd);
                    % [u_bc,deltaf,Gap] = Newton_Broyden_3Bodies(ii,Body1,Body2,Body3, ...
                    %     ContactType,ContactVariable,ContactFiniteDiference,Fext,AppliedDisp,bcInd);
    
                % Too large corrections are shortened (the first one contains the prescribed displacements)
                    if ii > 1
                        u_bc = u_bc*min(1,MaxCorrection/max(abs(u_bc)));
                    end

                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % Separation
                    Body1.u = Body1.u + lambda*u_bc(1:Body1.TotalDofs);
                    Body2.u = Body2.u + lambda*u_bc(Body1.TotalDofs + 1:Body1.TotalDofs + Body2.TotalDofs);
                    Body3.u = Body3.u + lambda*u_bc(Body1.TotalDofs + Body2.TotalDofs + 1:end);
            
                    Body1.q = Body1.q + lambda*u_bc(1:Body1.TotalDofs);
                    Body2.q = Body2.q + lambda*u_bc(Body1.TotalDofs + 1:Body1.TotalDofs + Body2.TotalDofs);
                    Body3.q = Body3.q + lambda*u_bc(Body1.TotalDofs + Body2.TotalDofs + 1:end);
                    AppliedDisp(:) = 0; % Apply this load-step displacement increment only once
    
                    titer=toc;
                    titertot=titertot+titer;
                    converged = ~isnan(sum(deltaf));
                    status=printStatus(deltaf, u_bc, Re, i, ii, imax, steps, titertot, Gap);
                    [Body1,Body2,Body3] = BestStepThreeBodies(backtrack,lambda,Gap, ...
                    Body1,Body2,Body3,deltaf,ii,imax,converged);
                    if status || ~converged
                        break;
                    end
                end
                if status
                    break;
                end
            end

            if ~status
                error('Step %d: equilibrium is not found, reduce FrictionCoefficient or increase steps or FrictionVelocity',i)
            end

            [ContactVariable,ContactConverged] = UpdateMultipliers({Body1,Body2,Body3},ContactType,ContactVariable);
        end
       if ~converged
           error('nan detected')
       end
       if ~ContactConverged
           error('Step %d: friction and normal forces do not converge, reduce FrictionCoefficient',i)
       end
        Body1 = SaveResults(Body1,i,"last"); % options: "all", "last", each by (number) 
        Body2 = SaveResults(Body2,i,"last");
        Body3 = SaveResults(Body3,i,"last");
    end    
    
    % Report the X reactions at the three prescribed displacement DOFs.
    reactionDofs = [Body1.DisplInd(1), ...
        Body1.TotalDofs + Body2.DisplInd(1), ...
        Body1.TotalDofs + Body2.TotalDofs + Body3.DisplInd(1)];
    [found,reactionLocations] = ismember(reactionDofs,bcInd);
    if ~all(found)
        error('Could not map all prescribed displacement DOFs to the reaction vector.');
    end
    axialReactions = Reaction(reactionLocations);
    F_sol = axialReactions(1);
    F_GM = axialReactions(2);    F_GL = axialReactions(3);
    fprintf('Required axial reaction forces [Body1 Body2 Body3]: %.6g, %.6g, %.6g N\n',axialReactions);
    fprintf('Sum of axial reactions: %.6g N\n',sum(axialReactions));
    if ContactVariable.FrictionType == "Coulomb"
        fprintf('Friction (mu = %g): sum of the friction forces at the points %.6g N, maximum sliding velocity %.3g m/s\n', ...
            ContactVariable.FrictionCoefficient, sum(vecnorm(ContactVariable.FrictionForces,2,2)), max(vecnorm(ContactVariable.SlidingVelocity,2,2)));
    end
    % 
    % % POST PROCESSING ###############################################
    figure
    hold on
    axis equal
    xlabel('\it{X}','FontName','Times New Roman','FontSize',[20])
    ylabel('\it{Y}','FontName','Times New Roman','FontSize',[20]),
    zlabel('Z [m]','FontName','Times New Roman','FontSize',[20]);
    visualization(Body1,Body1.q,'cyan',true);
    visualization(Body2,Body2.q,'red',true);
    visualization(Body3,Body3.q,'blue',true);
    % 
    % PostProcessing(Body1,false,false) 
    % PostProcessing(Body2,false,false) 
    % PostProcessing(Body3,false,false)
    % 
    % CleanTemp(Body1, cleaningAfter)
    % CleanTemp(Body2, cleaningAfter)
    % CleanTemp(Body3, cleaningAfter)