function [Ff,Kf,Settings] = FrictionForce(Bodies,Settings,Active)

    % Coulomb friction: force = -mu * N * v/sqrt(|v|^2 + v0^2), v is the sliding velocity of the slave point
    % along the master face, v0 smooths the jump at v = 0
    if ~isfield(Settings,'TimeStep') || ~isfield(Settings,'q_start')
        error("Coulomb friction needs ContactVariable.TimeStep and ContactVariable.q_start for each loading step.");
    end

    mu = Settings.FrictionCoefficient;
    v0 = Settings.FrictionVelocity;
    dt = Settings.TimeStep;

    Pairs = ContactPairs(Bodies);

    offset = zeros(1,numel(Bodies) + 1);
    for ii = 1:numel(Bodies)
        offset(ii+1) = offset(ii) + Bodies{ii}.TotalDofs;
    end

    Ff = zeros(offset(end),1); % friction force acting on the bodies
    Kf = zeros(offset(end));   % its derivative dFf/dq (for the given normal force)

    Normal = zeros(size(Active));
    Normal(Active) = Settings.NormalForce(Active); % is updated in UpdateMultipliers
    Settings.SlidingVelocity = zeros(numel(Active),3);
    Settings.FrictionForces = zeros(numel(Active),3); % acting on the slave points

    counter = 0;
    for ii = 1:size(Pairs,1) % loop over all contact pairs
        Slave = Bodies{Pairs(ii,1)};
        Master = Bodies{Pairs(ii,2)};
        nPoints = size(Slave.IsoData,1);
        PointIds = find(Normal(counter + (1:nPoints)) > 0);

        if ~isempty(PointIds)
            SurfaceShape1 = BuildBeamSurfaceMatrixLocal(Slave); % SurfacePoints = SurfaceShape * q
            SurfaceShape2 = BuildBeamSurfaceMatrixLocal(Master);

            % Positions at the beginning of the loading step
            q1 = full(Settings.q_start{Pairs(ii,1)}(:));
            q2 = full(Settings.q_start{Pairs(ii,2)}(:));
            Points1 = reshape(full(SurfaceShape1*q1),3,[]);
            Points2 = reshape(full(SurfaceShape2*q2),3,[]);

            DOFs = [offset(Pairs(ii,1)) + (1:Slave.TotalDofs), offset(Pairs(ii,2)) + (1:Master.TotalDofs)];
            dq = [full(Slave.q(:)) - q1; full(Master.q(:)) - q2];

            for i = 1:numel(PointIds)
                id = counter + PointIds(i);
                faceNodes = Master.BodyFaces(Settings.Faces(id),:);
                nEdges = numel(faceNodes);

                % Tangential directions of the face (the same plane as in FacetGaps)
                Corners = Points2(:,faceNodes);
                if nEdges == 4
                    n = cross(Corners(:,3) - Corners(:,1),Corners(:,4) - Corners(:,2));
                else
                    n = cross(Corners(:,2) - Corners(:,1),Corners(:,3) - Corners(:,1));
                end
                T = null(n'/norm(n))';

                % Master point opposite to the slave point, as a combination of the corners
                Center = mean(Corners,2);
                X = T*(Corners - Center);
                weights = 1/nEdges + (T*(Points1(:,PointIds(i)) - Center))'*((X*X')\X);

                % Sliding velocity
                ShapeMaster = zeros(3,Master.TotalDofs);
                for k = 1:nEdges
                    ShapeMaster = ShapeMaster + weights(k)*full(SurfaceShape2(3*(faceNodes(k)-1) + (1:3),:));
                end
                J = T*[full(SurfaceShape1(3*(PointIds(i)-1) + (1:3),:)) -ShapeMaster];
                v = J*dq/dt;
                v_norm = sqrt(v'*v + v0^2);

                % Assemblance
                N = Normal(id);
                Ff_loc = -mu*N*v/v_norm;
                Ff(DOFs) = Ff(DOFs) + J'*Ff_loc;
                Kf(DOFs,DOFs) = Kf(DOFs,DOFs) - mu*N/dt * J'*(eye(2)/v_norm - v*v'/v_norm^3)*J;

                Settings.SlidingVelocity(id,:) = (T'*v)';
                Settings.FrictionForces(id,:) = (T'*Ff_loc)';
            end
        end

        counter = counter + nPoints;
    end
