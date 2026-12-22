
function [NodeInx, Distance, ClosestNodesFace] = my_knnsearch_casadi(Nodes, face_mean_projected)

    import casadi.*

    nFaces = size(face_mean_projected, 1);

    % Squared distances to the three nodes
    d1 = (face_mean_projected(:,1)-Nodes(1,1)).^2 + ...
         (face_mean_projected(:,2)-Nodes(1,2)).^2 + ...
         (face_mean_projected(:,3)-Nodes(1,3)).^2;

    d2 = (face_mean_projected(:,1)-Nodes(2,1)).^2 + ...
         (face_mean_projected(:,2)-Nodes(2,2)).^2 + ...
         (face_mean_projected(:,3)-Nodes(2,3)).^2;

    d3 = (face_mean_projected(:,1)-Nodes(3,1)).^2 + ...
         (face_mean_projected(:,2)-Nodes(3,2)).^2 + ...
         (face_mean_projected(:,3)-Nodes(3,3)).^2;

    idxCell = cell(nFaces,1);
    distCell = cell(nFaces,1);
    closestCell = cell(nFaces,1);

    for i = 1:nFaces

        % Compare node 1 and node 2
        cond12 = d1(i) <= d2(i);

        d12 = if_else(cond12, d1(i), d2(i));
        idx12 = if_else(cond12, 1, 2);

        % Compare the closest of 1,2 with node 3
        cond123 = d12 <= d3(i);

        dmin = if_else(cond123, d12, d3(i));
        idx = if_else(cond123, idx12, 3);

        % Store results
        idxCell{i} = idx;
        distCell{i} = sqrt(dmin);

        % Select corresponding node coordinates
        closestCell{i} = if_else(idx == 1, Nodes(1,:), ...
                            if_else(idx == 2, Nodes(2,:), Nodes(3,:)));

    end

    NodeInx = vertcat(idxCell{:});
    Distance = vertcat(distCell{:});
    ClosestNodesFace = vertcat(closestCell{:});

end
