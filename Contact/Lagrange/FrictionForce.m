function [FrictionLoad,FrictionForces] = FrictionForce(Bodies,Settings)

    % Coulomb friction: force = -mu * N * v/sqrt(|v|^2 + v0^2), v is the given velocity of the slave body relative
    % to the master body, projected onto the master face, v0 smooths the jump at v = 0
    mu = Settings.FrictionCoefficient;
    v0 = Settings.FrictionVelocity;
    Normal = Settings.NormalForce;

    Pairs = ContactPairs(Bodies);

    offset = zeros(1,numel(Bodies) + 1);
    for ii = 1:numel(Bodies)
        offset(ii+1) = offset(ii) + Bodies{ii}.TotalDofs;
    end

    FrictionLoad = zeros(offset(end),1); % friction force acting on the bodies
    FrictionForces = zeros(numel(Normal),3); % acting on the slave points

    counter = 0;
    for ii = 1:size(Pairs,1) % loop over all contact pairs
        Slave = Bodies{Pairs(ii,1)};
        Master = Bodies{Pairs(ii,2)};
        nPoints = size(Slave.IsoData,1);
        PointIds = find(Normal(counter + (1:nPoints)) > 0);

        if ~isempty(PointIds)
            Velocity = [Settings.Velocity(Pairs(ii,1)) - Settings.Velocity(Pairs(ii,2)); 0; 0]; % along X

            SurfaceShape1 = BuildBeamSurfaceMatrixLocal(Slave); % SurfacePoints = SurfaceShape * q
            SurfaceShape2 = BuildBeamSurfaceMatrixLocal(Master);
            Points1 = reshape(full(SurfaceShape1*Slave.q(:)),3,[]);
            Points2 = reshape(full(SurfaceShape2*Master.q(:)),3,[]);

            DOFs = [offset(Pairs(ii,1)) + (1:Slave.TotalDofs), offset(Pairs(ii,2)) + (1:Master.TotalDofs)];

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

                ShapeSlave = full(SurfaceShape1(3*(PointIds(i)-1) + (1:3),:));
                ShapeMaster = zeros(3,Master.TotalDofs);
                for k = 1:nEdges
                    ShapeMaster = ShapeMaster + weights(k)*full(SurfaceShape2(3*(faceNodes(k)-1) + (1:3),:));
                end

                % Assemblance, opposite forces on the slave and master
                v = T'*(T*Velocity);
                Ff_loc = -mu*Normal(id)*v/sqrt(v'*v + v0^2);
                FrictionLoad(DOFs) = FrictionLoad(DOFs) + [ShapeSlave -ShapeMaster]'*Ff_loc;
                FrictionForces(id,:) = Ff_loc';
            end
        end

        counter = counter + nPoints;
    end
