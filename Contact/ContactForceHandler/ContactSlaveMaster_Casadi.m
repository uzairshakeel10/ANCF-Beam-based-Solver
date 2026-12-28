function [Fcont, Ftarg, Gap] = ContactSlaveMaster_Casadi(ContactBody,TargetBody,Settings, ContactType)

    % All surface points are processed, non-contacting points add exactly zero (if_else)

    import casadi.*

    Shape_cont = ContactBody.Shape;
    Shape_targ = TargetBody.Shape;

    nPts = size(ContactBody.IsoData,1);

    Fcont = SX.zeros(ContactBody.TotalDofs,1);
    Ftarg = SX.zeros(TargetBody.TotalDofs,1);

    Outcome = FindProjection_Casadi(ContactBody, TargetBody);
    assert(size(Outcome.Gap,1) == nPts, 'ContactSlaveMaster_Casadi: unexpected number of points');

    nElem = size(Outcome.ElementWeights,2);
    Active = Outcome.Active;

    % hard penalty acts on penetrating points, smoothed one on all points near the target
    if Settings.Smooth
        ForceSet = Outcome.Selected;
    else
        ForceSet = Active;
    end

    CurrentGap = if_else(Active, -Outcome.Gap, 0);   % |gap| of active points (gap < 0)

    for i = 1:nPts
        c = ForceSet(i);

        Data.PointProjected      = Outcome.PointProjected(i,:);
        Data.IsoCoorProjected    = Outcome.IsoCoorProjected(i,:);
        Data.ContactPoint        = Outcome.ContactPoint(i,:);
        Data.IsoCoordContactPoint= Outcome.IsoCoordContactPoint(i,:);
        Data.ElementContactPoint = Outcome.ElementContactPoint(i);
        Data.Gap                 = Outcome.Gap(i);
        Data.NormalProjected     = Outcome.NormalProjected(i,:);
        Data.ContactPointNormals = Outcome.ContactPointNormals(i,:);

        if Settings.Smooth
            % smoothed gap: -s*log(1 + exp(-gap/s)), gap is taken to the plane of the face
            s = Settings.Smoothing; %1e-5
            x = -Outcome.PlaneGap(i) / s;
            Data.Gap = -s * (fmax(x,0) + log(1 + exp(-abs(x))));
            % action = -reaction along the target normal
            Data.ContactPointNormals = -Data.NormalProjected;
        end

        [Fcont_loc, Ftarg_loc] = ContactType(Settings.Penalty, ContactBody, TargetBody, Data);

        % contact body: element and iso-coordinates are known constants
        Xi_cont   = Data.IsoCoordContactPoint;
        DOFs_cont = ContactBody.xloc(Data.ElementContactPoint,:);
        Fcont(DOFs_cont) = Fcont(DOFs_cont) + ...
            if_else(c, Shape_cont(Xi_cont(1),Xi_cont(2),Xi_cont(3))' * Fcont_loc, 0);

        % target body: element is given by one-hot weights
        Xi_targ = Data.IsoCoorProjected;
        Ftarg_i = Shape_targ(Xi_targ(1),Xi_targ(2),Xi_targ(3))' * Ftarg_loc;
        for e = 1:nElem
            DOFs_targ = TargetBody.xloc(e,:);
            if nElem == 1
                contrib = Ftarg_i;
            else
                contrib = Outcome.ElementWeights(i,e) * Ftarg_i;
            end
            Ftarg(DOFs_targ) = Ftarg(DOFs_targ) + if_else(c, contrib, 0);
        end
    end

    GapMax = SX(0);
    for i = 1:nPts
        GapMax = fmax(GapMax, CurrentGap(i));
    end

    Gap.Total      = sum1(CurrentGap);
    Gap.Maximum    = GapMax;
    Gap.Area       = NaN;
    Gap.Points     = [if_else(repmat(Active,1,3), Outcome.PointProjected, 0), CurrentGap];
    Gap.Active     = Active;
