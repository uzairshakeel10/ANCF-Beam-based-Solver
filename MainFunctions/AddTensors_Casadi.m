function Body = AddTensors_Casadi(Body)
        
    SolverRoot = fileparts(fileparts(mfilename('fullpath'))); % repository folder, independent of pwd
    path = 'TensorDerivations\' + Body.ElementType + '\' ;
    
    
    
    TempRoot = fullfile(SolverRoot, 'Temp'); % Creation of temporal folder   
    % Create Temp root if missing
    if ~isfolder(TempRoot)
        mkdir(TempRoot);
    else 
        bodyFolder = fullfile(TempRoot, Body.Name);
        % if isfolder(bodyFolder)
        %    warning('off', 'MATLAB:rmpath:DirNotFound');
        %    rmdir(bodyFolder,'s');
        %    warning('on', 'MATLAB:rmpath:DirNotFound')
        % end   
    end
    
    % Create folder for the specific body
    bodyFolder = fullfile(TempRoot, Body.Name);

    % Rebuild the body folder every time: an existing folder may hold the
    % functions of another element / material / scheme from an earlier run
    % with the same body name (it would be used silently otherwise)
    if isfolder(bodyFolder)
        if any(strcmp(strsplit(matlabpath, pathsep), bodyFolder))
            rmpath(bodyFolder);
        end
        rmdir(bodyFolder, 's');
    end

    if ~isfolder(bodyFolder)
        mkdir(bodyFolder);
        % Add shape function
        ShapeFunctionFolder = fullfile(SolverRoot, 'TensorDerivations', Body.ElementType, 'Matlab', 'ShapeFunctions', Body.ElementName);
        copyfile(fullfile(ShapeFunctionFolder, '*'), bodyFolder, 'f');  % Copy all files from source to bodyFolder
    
        % Construct the function name
        function_name = 'ANCF'+Body.ElementName+Body.MaterialName;
        
        % Add files for inner energy calculations based on Matlab
        srcFolder = fullfile(SolverRoot, 'MaterialsSecondKirhhoff');
        srcFile = fullfile(srcFolder, Body.MaterialName + ".m"); 
        destFile = fullfile(bodyFolder, 'PiolaSecondTensor.m');
        copyfile(srcFile, destFile, 'f'); % force overwrite
    
    
         switch Body.FiniteDiference 
           case "AceGen"   
                disp("For chosen finite difference scheme, deformations are ony finite and displacement-based")    
                Body.DeformationType = "Finite";
                Body.SolutionBase = "Displacement";
                   
    
                pathAceGen = path + 'AceGen'; 
                files = dir(fullfile(SolverRoot, pathAceGen, '**', function_name + '.m') );
                    
                if ~isempty(files) % Check 
                    srcFile = fullfile(files(1).folder, files(1).name);
                    destFile = fullfile(bodyFolder, 'AceGenForce.m');
                    copyfile(srcFile, destFile, 'f'); 
                        
                    % some modifications to AceGen file for MEX
                    lines = readlines(destFile);
                        
                    pattern_check = contains(lines(15), "persistent v") && contains(lines(16), "if size(v)<") && contains(lines(17), "v=zeros");
                        
                    if pattern_check
                       % Extract the number N from 'v=zeros(N,...'
                       n = regexp(lines(17), 'v\s*=\s*zeros\((\d+)', 'tokens', 'once');
                       if ~isempty(n)
                           lines(15) = "v=zeros(" + n{1} + ",'double');";
                           lines(16) = "";
                           lines(17) = "";
                           lines(18) = "";
                       end
                     end
                     writelines(lines, destFile);
                       
                else
                    error('This element is not yet implemented in AceGen');  
                end
    
           case {"Matlab", "Matlab_automatic"}   
                                                
                 if Body.SolutionBase == "Position"
                    disp("For chosen finite difference and solution-based scheme, deformations are only finite")
                    Body.DeformationType = "Finite"; 
                 end
               
             case "Casadi"
                import casadi.*
                disp("For chosen finite difference scheme, deformations are ony finite and position-based")    
                Body.DeformationType = "Finite";
                Body.SolutionBase = "Position";
                pathCasadi= path + 'Casadi';
                files = dir(fullfile(SolverRoot, pathCasadi, '**', function_name + '.casadi') );
                if ~isempty(files) % Check 
                    srcFile = fullfile(files(1).folder, files(1).name);
                    destFile = fullfile(bodyFolder, 'Casadi.casadi');
                    copyfile(srcFile, destFile, 'f'); 
                    Body.CasadiForce = Function.load(char(destFile));
    
                else
                    error('This element is not yet implemented with Casadi');  
                end
    
                 
           otherwise
                error('****** Choose correct Finite Diference scheme ******\n')
         end    
    
         tensorPath = fullfile(SolverRoot, 'TensorDerivations');
    
        if isfolder(tensorPath)
            pathsToRemove = strsplit(genpath(tensorPath), pathsep);
            currentPaths = strsplit(path, pathsep);
        
            pathsToRemove = pathsToRemove(ismember(pathsToRemove, currentPaths));
        
            if ~isempty(pathsToRemove)
                rmpath(strjoin(pathsToRemove, pathsep));
            end
        end
    
         addpath(bodyFolder);    
         Body.BodyFolder = bodyFolder;
    end
    
    

     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     Body.SurfacefunctionName = "Build" + Body.ElementType + "Surface";     
     
     
    import casadi.*
    
    L = Body.Length.Ln;
    W = Body.Length.Z;
    H = Body.Length.Y;
    
    %% 0. Symbols of the body DOFs
    % Used to build symbolic functions (e.g. ContactForceCasadi).
    % Body.q / Body.u hold the numeric state.
    Body.uSym = SX.sym(char("u_" + Body.Name), Body.TotalDofs, 1);
    Body.qSym = SX.sym(char("q_" + Body.Name), Body.TotalDofs, 1);

    %% 1. Symbolic variables
    
    xi   = SX.sym('xi');
    eta  = SX.sym('eta');
    zeta = SX.sym('zeta');
    
    % Determine number of element DOFs from the shape function
    Ntest = Shape_(L,H,W,0,0,0);
    ndof = size(Ntest,2);
    
    q   = SX.sym('q',ndof,1);
    q0  = SX.sym('q0',ndof,1);
    u   = SX.sym('u',ndof,1);
    q0f = SX.sym('q0f',ndof,1);
    
    %% 2. Shape functions
    
    N  = Shape_(L,H,W,xi,eta,zeta);
    
    Nx = Shape_xi_(L,H,W,xi,eta,zeta);
    Ny = Shape_eta_(L,H,W,xi,eta,zeta);
    Nz = Shape_zeta_(L,H,W,xi,eta,zeta);
    
    Body.Shape = Function('Shape', ...
        {xi,eta,zeta},{N});
    
    Body.Shape_xi = Function('Shape_xi', ...
        {xi,eta,zeta},{Nx});
    
    Body.Shape_eta = Function('Shape_eta', ...
        {xi,eta,zeta},{Ny});
    
    Body.Shape_zeta = Function('Shape_zeta', ...
        {xi,eta,zeta},{Nz});
    
    %% 3. Natural-coordinate gradient
    
    Nm_xi = [Nx; Ny; Nz];
    
    A = [Nx*q, Ny*q, Nz*q];
    
    Body.Nm_xi = Function('Nm_xi', ...
        {xi,eta,zeta},{Nm_xi});
    
    Body.nabla_by_xi = Function('nabla_by_xi', ...
        {q,xi,eta,zeta},{A});
    
    %% 4. Deformation gradient
    
    % Keep the original formulation, but ensure that
    % DeformationGradient is CasADi-compatible.
    
    nabla_handle = @(var,x,y,z) ...
        [Shape_xi_(L,H,W,x,y,z)*var, ...
         Shape_eta_(L,H,W,x,y,z)*var, ...
         Shape_zeta_(L,H,W,x,y,z)*var];
    
    F = DeformationGradient( ...
        Body.SolutionBase,q,q0,u,xi,eta,zeta,nabla_handle);
    
    Body.F = Function('F', ...
        {q,q0,u,xi,eta,zeta},{F});
    
    %% 5. Derivative of deformation gradient
    
    % CasADi stores matrices, not MATLAB page-wise tensors.
    % Each column contains vec(dF/dq_i).
    
    dF_dq = jacobian(reshape(F,9,1),q);
    
    Body.dF_dq = Function('dF_dq', ...
        {q,q0,u,xi,eta,zeta},{dF_dq});
    
    %% 6. Green-Lagrange strain
    
    if Body.DeformationType == "Small"
    
        E = 0.5*(F + F');
    
    else
    
        E = 0.5*(F'*F - SX.eye(3));
    
    end
    
    Body.E = Function('E', ...
        {q,q0,u,xi,eta,zeta},{E});
    
    %% 7. Strain derivative
    
    dF = SX.sym('dF',3,3);
    Fs = SX.sym('Fs',3,3);
    
    if Body.DeformationType == "Small"
    
        dEdq = 0.5*(dF' + dF);
    
    else
    
        dEdq = 0.5*(dF'*Fs + Fs'*dF);
    
    end
    
    Body.dEdq = Function('dEdq', ...
        {dF,Fs},{dEdq});
    
    %% 8. Fiber directions and second Piola stress
    
    Fsym = SX.sym('Fsym',3,3);
    
    if Body.Fibers
    
        % Fiber direction measured in brick configuration
        a0 = Body.Dvec(end-6:end-4)';
    
        A0f = [ ...
            Shape_xi_(L,H,W,xi,eta,zeta)*q0f, ...
            Shape_eta_(L,H,W,xi,eta,zeta)*q0f, ...
            Shape_zeta_(L,H,W,xi,eta,zeta)*q0f];
    
        F0f = A0f * diag([2/L,2/H,2/W]);
    
        af = F0f*a0(:);
    
        S = PiolaSecondTensor(Fsym,Body.const,af);
    
        Body.S = Function('S', ...
            {Fsym,q0f,xi,eta,zeta},{S});
    
    else
    
        S = PiolaSecondTensor(Fsym,Body.const);
    
        Body.S = Function('S', ...
            {Fsym},{S});
    
    end
    
    %% 9. Cauchy stress
    
    Ssym = SX.sym('Ssym',3,3);
    
    Sigma = (Fsym*Ssym*Fsym')/det(Fsym);
    
    Body.Sigma = Function('Sigma', ...
        {Fsym,Ssym},{Sigma});
    
    %% 10. Surface function
    
    Body.SurfacefunctionName = ...
        "Build" + Body.ElementType + "Surface";
    Body.NodeSphere = feval("MaxNode" + Body.ElementType + "Dimension", Body); % space around node for possible contact check;
    
    Body.Results = [];
    
    SurfaceShape = BuildBeamSurfaceMatrixLocal(Body);
    
    nSurfacePoints = size(SurfaceShape,1)/3;
    
    % surface points depend on all body DOFs (q above is one element only)
    qBody = SX.sym('qBody', Body.TotalDofs, 1);
    SurfacePoints = reshape( ...
        SurfaceShape*qBody,3,nSurfacePoints)';

    Body.SurfacePointsFunction = Function( ...
        'SurfacePoints',{qBody},{SurfacePoints});
