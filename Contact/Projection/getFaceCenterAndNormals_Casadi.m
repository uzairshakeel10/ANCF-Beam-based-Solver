function [face_mean_nodes, face_normals] = getFaceCenterAndNormals_Casadi(faces, nodes)
% CasADi version of getFaceCenterAndNormals_quad / getFaceCenterAndNormals_tri.
%   faces : nF x 3 (triangles) or nF x 4 (quads), numeric indices
%   nodes : nP x 3, SX (or numeric)
% Center: incenter (triangles) or vertex average (quads).
% Normal: normalized cross(P2-P1, P3-P2) (inward, as in the original functions).

    P1 = nodes(faces(:,1),:);
    P2 = nodes(faces(:,2),:);
    P3 = nodes(faces(:,3),:);

    if size(faces,2) == 4
        P4 = nodes(faces(:,4),:);
        face_mean_nodes = (P1 + P2 + P3 + P4)/4;
    else
        a = RowNorm(P2 - P3);
        b = RowNorm(P3 - P1);
        c = RowNorm(P1 - P2);
        s = a + b + c;
        face_mean_nodes = repmat(a./s,1,3).*P1 + repmat(b./s,1,3).*P2 + repmat(c./s,1,3).*P3;
    end

    v1 = P2 - P1;
    v2 = P3 - P2;
    n  = RowCross(v1, v2);
    face_normals = n ./ repmat(RowNorm(n),1,3);
end

function c = RowCross(a, b)
    c = [a(:,2).*b(:,3) - a(:,3).*b(:,2), ...
         a(:,3).*b(:,1) - a(:,1).*b(:,3), ...
         a(:,1).*b(:,2) - a(:,2).*b(:,1)];
end

function n = RowNorm(a)
    n = sqrt(a(:,1).^2 + a(:,2).^2 + a(:,3).^2);
end
