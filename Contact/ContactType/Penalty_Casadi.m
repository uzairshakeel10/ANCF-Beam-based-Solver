function [Fcont_loc, Ftarg_loc] = Penalty_Casadi(penalty, ContactBody, TargetBody, Data)
% CasADi version of Penalty.
% Only the local forces are returned: the element of the projected point is
% symbolic (one-hot weights), so DOF assembly and shape-function evaluation
% are done in ContactSlaveMaster_Casadi.
%   Data : one row of the Outcome of FindProjection_Casadi

        gap = Data.Gap;

        Normal_targ = reshape(Data.NormalProjected,3,1);
        Normal_cont = reshape(Data.ContactPointNormals,3,1);

        Ftarg_loc = penalty * gap * Normal_targ; % normal outward, but gap is negative
        Fcont_loc = penalty * gap * Normal_cont; % normal outward, but gap is negative
end
