function [Outcome,Inside] = FindProjection_Casadi(BodyToProject, Body)
% CasADi version of FindProjection.
% BodyToProject.q and Body.q are CasADi SX vectors.
%
% Because the set of contacting points depends on q, it can not be used to
% size the output. Instead ALL surface points of BodyToProject are processed
% and Outcome is a struct of arrays (one row per point) with an additional
% field 'Active' (0/1 SX): point selected by SelectingProjectedPoints AND
% penetrating (Inside). Everything downstream must be gated by Active.

    tol = 2*sqrt(eps);
    nIterIso = 10;   % Newton iterations for the iso-coordinates

    [PointsToProject,isoData,pointSelected,pointNormals] = SelectingProjectedPoints_Casadi(BodyToProject, Body, tol);

    [distances,project_pts,Wface,projected_normals,ElemWeights,Inside,PlaneGap] = ProjectPoints_Casadi(Body,PointsToProject);

    Active = pointSelected .* Inside;

    % ----- iso-coordinates of the projected points on the target body -----
    q = Body.q;
    xloc = Body.xloc;
    nElem = size(ElemWeights,2);
    nPts = size(PointsToProject,1);

    % initial guess: average iso-coordinates of the projected face
    faces = Body.BodyFaces;
    isoFace = zeros(size(faces,1),3);
    for k = 1:size(faces,2)
        isoFace = isoFace + Body.IsoData(faces(:,k),1:3);
    end
    isoFace = isoFace / size(faces,2);
    Xi0 = Wface * isoFace;

    % element DOFs as columns (ndof x nElem)
    Qe = cell(1,nElem);
    for e = 1:nElem
        Qe{e} = q(xloc(e,:));
    end
    Qe = horzcat(Qe{:});

    IsoCoorProjected = cell(nPts,1);
    for i = 1:nPts
        if nElem == 1
            qk = Qe;
        else
            qk = Qe * ElemWeights(i,:).';   % DOFs of the (one-hot) projected element
        end
        IsoCoorProjected{i} = FindIsoCoord_Casadi(Body.Shape, Body.nabla_by_xi, qk, ...
                                                   project_pts(i,:), Xi0(i,:), nIterIso);
    end
    IsoCoorProjected = vertcat(IsoCoorProjected{:});

    Outcome.PointProjected       = project_pts;          % nPts x 3   SX
    Outcome.IsoCoorProjected     = IsoCoorProjected;     % nPts x 3   SX
    Outcome.ElementWeights       = ElemWeights;          % nPts x nElem (one-hot) SX
    Outcome.ContactPoint         = PointsToProject;      % nPts x 3   SX
    Outcome.IsoCoordContactPoint = isoData(:,1:3);       % nPts x 3   numeric
    Outcome.ElementContactPoint  = isoData(:,4);         % nPts x 1   numeric
    Outcome.Gap                  = distances;            % nPts x 1   SX (negative = penetration)
    Outcome.NormalProjected      = projected_normals;    % nPts x 3   SX
    Outcome.ContactPointNormals  = pointNormals;         % nPts x 3   SX
    Outcome.Active               = Active;               % nPts x 1   SX (0/1)
    Outcome.Selected             = pointSelected;        % nPts x 1   SX (0/1) near the target
    Outcome.PlaneGap             = PlaneGap;             % nPts x 1   SX signed distance to the face plane
end
