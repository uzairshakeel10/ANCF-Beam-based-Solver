function [Fcont, Ftarg, Gap] = ContactSlaveMaster_CasadiMapped(ContactBody,TargetBody,Settings,ContactType)
% Memory-lean version of ContactSlaveMaster_Casadi (same contact law and
% outputs). Instead of one SX graph holding every surface point, the chain
% is split into
%   Stage 1 (SX Function, all points at once, cheap):
%       surface points of the contact body, their normals and the
%       "near the target" flags (SelectingProjectedPoints_Casadi)
%   Point   (SX Function for ONE point, mapped over all points):
%       nearest target face, projection, iso-coordinates on the target
%       element, contact law, target-force assembly
% and they are combined in an MX graph. The expression size therefore no
% longer grows with the number of surface points, which avoids the
% std::bad_alloc of the single-graph build on larger meshes.
%
% ContactBody.q, TargetBody.q : MX column vectors (symbols of the caller)
% Settings : .Penalty, .Smoothing (MX scalars), .Smooth (logical)
% Gap fields (MX): Total, Maximum, Points (nPts x 4), Active (nPts x 1)

    import casadi.*

    tol = 2*sqrt(eps);
    nIterIso = 10;
    n1 = ContactBody.TotalDofs;
    n2 = TargetBody.TotalDofs;
    nPts = size(ContactBody.IsoData,1);

    % ---------------- Stage 1: contact-body points and normals --------------
    q1s = SX.sym('q1',n1,1);
    q2s = SX.sym('q2',n2,1);
    CB = ContactBody;  CB.q = q1s;
    TB = TargetBody;   TB.q = q2s;
    [P,isoData,sel,nrm] = SelectingProjectedPoints_Casadi(CB, TB, tol);
    Stage1 = Function('ContactStage1', {q1s,q2s}, {P.', nrm.', sel.'});

    % ---------------- Point function (one slave point) ----------------------
    p   = SX.sym('p',3,1);
    nc  = SX.sym('nc',3,1);
    sl  = SX.sym('sel');
    q2p = SX.sym('q2',n2,1);
    pen = SX.sym('penalty');
    sm  = SX.sym('smoothing');
    TB.q = q2p;

    [dist,pp,Wface,pn,EW,inside,dplane] = ProjectPoints_Casadi(TB, p.');
    active = sl * inside;

    % iso-coordinates of the projected point on the (one-hot) target element
    faces = TB.BodyFaces;
    isoFace = zeros(size(faces,1),3);
    for k = 1:size(faces,2)
        isoFace = isoFace + TB.IsoData(faces(:,k),1:3);
    end
    isoFace = isoFace / size(faces,2);
    Xi0 = Wface * isoFace;
    nElem = size(EW,2);
    Qe = cell(1,nElem);
    for e = 1:nElem
        Qe{e} = q2p(TB.xloc(e,:));
    end
    Qe = horzcat(Qe{:});
    if nElem == 1
        qk = Qe;
    else
        qk = Qe * EW.';
    end
    xiT = FindIsoCoord_Casadi(TB.Shape, TB.nabla_by_xi, qk, pp, Xi0, nIterIso);

    Data.PointProjected      = pp;
    Data.IsoCoorProjected    = xiT;
    Data.ContactPoint        = p.';
    Data.Gap                 = dist;
    Data.NormalProjected     = pn;
    Data.ContactPointNormals = nc.';
    if Settings.Smooth
        x = -dplane / sm;
        Data.Gap = -sm * (fmax(x,0) + log(1 + exp(-abs(x))));
        Data.ContactPointNormals = -pn;
        c = sl;
    else
        c = active;
    end
    [Fcont_loc, Ftarg_loc] = ContactType(pen, ContactBody, TB, Data);

    FtI = TB.Shape(xiT(1),xiT(2),xiT(3))' * Ftarg_loc;
    Ft = SX.zeros(n2,1);
    for e = 1:nElem
        if nElem == 1
            Ft(TB.xloc(e,:)) = Ft(TB.xloc(e,:)) + FtI;
        else
            Ft(TB.xloc(e,:)) = Ft(TB.xloc(e,:)) + EW(e) * FtI;
        end
    end

    PointFun = Function('ContactPoint', {p,nc,sl,q2p,pen,sm}, ...
        {if_else(c, Fcont_loc, 0), if_else(c, Ft, 0), if_else(active, -dist, 0), active, pp.'});
    % points are independent: evaluate them on parallel threads
    nThreads = feature('numcores');
    if nThreads > 1
        PointMap = PointFun.map(nPts, 'thread', nThreads);
    else
        PointMap = PointFun.map(nPts, 'serial');
    end

    % ---------------- MX graph ----------------------------------------------
    [Pm, Nm, Sm] = Stage1(ContactBody.q, TargetBody.q);
    [FcL, FtL, CG, ACT, PP] = PointMap(Pm, Nm, Sm, TargetBody.q, Settings.Penalty, Settings.Smoothing);

    % contact body: point element and iso-coordinates are constants, so the
    % assembly is a constant sparse matrix  Fcont = A * vec(FcL)
    nde = size(ContactBody.xloc,2);
    rows = zeros(3*nde*nPts,1); cols = rows; vals = rows; k = 0;
    for i = 1:nPts
        Ni = full(ContactBody.Shape(isoData(i,1), isoData(i,2), isoData(i,3)));   % 3 x nde
        dofs = ContactBody.xloc(isoData(i,4),:);
        [cc, rr] = meshgrid(3*(i-1) + (1:3), dofs);
        idx = k + (1:3*nde);
        rows(idx) = rr(:); cols(idx) = cc(:); vals(idx) = reshape(Ni.',[],1);
        k = k + 3*nde;
    end
    A = DM(sparse(rows, cols, vals, n1, 3*nPts));

    Fcont = mtimes(A, reshape(FcL, 3*nPts, 1));
    Ftarg = sum2(FtL);

    Gap.Total   = sum2(CG);
    Gap.Maximum = mmax(CG);
    Gap.Area    = NaN;
    Gap.Points  = [PP.' .* repmat(ACT.',1,3), CG.'];
    Gap.Active  = ACT.';
end
