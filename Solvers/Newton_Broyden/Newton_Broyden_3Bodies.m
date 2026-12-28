function [u_bc,deltaf,Gap,GapMax,Reaction] = Newton_Broyden_3Bodies(ii,Body1,Body2,Body3,ContactType,ContactVariable,ContactFiniteDiference,Fext,AppliedDisp,bcInd)

         bc = [Body1.bc Body2.bc Body3.bc];
         n1 = Body1.TotalDofs;
         n2 = Body2.TotalDofs;
         n3 = Body3.TotalDofs;
         totalDofs = n1+n2+n3;
         displacementControl = nargin >= 10;
         CalculateStiffness = false;
         persistent Bn_m1 ff_bc_old u_bc_old

         % Elastic and contact forces
         [~,Fe1] = InnerForce(Body1,CalculateStiffness);
         [~,Fe2] = InnerForce(Body2,CalculateStiffness);
         [~,Fe3] = InnerForce(Body3,CalculateStiffness);
         [Body1.ContactRole,Body2.ContactRole] = deal("slave","master");
         [~,Fc1,Gap1] = Contact(Body1,Body2,ContactType,ContactVariable,ContactFiniteDiference,CalculateStiffness);
         [Body3.ContactRole,Body2.ContactRole] = deal("slave","master");
         [~,Fc2,Gap2] = Contact(Body2,Body3,ContactType,ContactVariable,ContactFiniteDiference,CalculateStiffness);
         [Body1.ContactRole,Body3.ContactRole] = deal("slave","master");
         [~,Fc3,Gap3] = Contact(Body1,Body3,ContactType,ContactVariable,ContactFiniteDiference,CalculateStiffness);

         idx13 = [1:n1, n1+n2+(1:n3)];
         Fc3_extend = zeros(totalDofs,1);
         Fc3_extend(idx13) = Fc3;
         Fc = [Fc1; zeros(n3,1)] + [zeros(n1,1); Fc2] + Fc3_extend;
         Gap = Gap1.Total + Gap2.Total + Gap3.Total;
         Gap12Max.gap = Gap1.Maximum;
         Gap13Max.gap = Gap3.Maximum;
         Gap23Max.gap = Gap2.Maximum;
         GapMax = Gap12Max;
         if Gap13Max.gap > GapMax.gap
             GapMax = Gap13Max;
         end
         if Gap23Max.gap > GapMax.gap
             GapMax = Gap23Max;
         end

         Fe = [Fe1; Fe2; Fe3];
         ff = Fe - Fext - Fc; % Fc as external force
         Reaction = [];

         if ii == 1
             % Stiffness matrix is calculated only at the first iteration
             [Ke1,~] = InnerForce(Body1);
             [Ke2,~] = InnerForce(Body2);
             [Ke3,~] = InnerForce(Body3);
             [Body1.ContactRole,Body2.ContactRole] = deal("slave","master");
             [Kc1,~,~] = Contact(Body1,Body2,ContactType,ContactVariable,ContactFiniteDiference);
             [Body3.ContactRole,Body2.ContactRole] = deal("slave","master");
             [Kc2,~,~] = Contact(Body2,Body3,ContactType,ContactVariable,ContactFiniteDiference);
             [Body1.ContactRole,Body3.ContactRole] = deal("slave","master");
             [Kc3,~,~] = Contact(Body1,Body3,ContactType,ContactVariable,ContactFiniteDiference);

             Kc1_extend = [Kc1 zeros(n1+n2,n3);
                           zeros(n3,totalDofs)];
             Kc2_extend = [zeros(n1,totalDofs);
                           zeros(n2+n3,n1) Kc2];
             Kc3_extend = zeros(totalDofs);
             Kc3_extend(idx13,idx13) = Kc3;
             Ke = [Ke1 zeros(n1,n2+n3);
                   zeros(n2,n1) Ke2 zeros(n2,n3);
                   zeros(n3,n1+n2) Ke3];
             Kfull = Ke - (Kc1_extend + Kc2_extend + Kc3_extend);

             if displacementControl
                 AppliedDisp = AppliedDisp(:);
                 ff_bc = ff + Kfull*AppliedDisp;
                 ff_bc(bcInd) = AppliedDisp(bcInd);
                 K_bc = Kfull;
                 K_bc(bcInd,:) = 0;
                 K_bc(:,bcInd) = 0;
                 diagInd = sub2ind(size(K_bc),bcInd,bcInd);
                 K_bc(diagInd) = -1;
                 freeInd = setdiff(1:totalDofs,bcInd);
                 forceScale = max(norm(Fe(freeInd))+norm(Fc(freeInd)),1);
                 deltaf = ff_bc(freeInd)/forceScale;
                 Reaction = ff(bcInd);
             else
                 K_bc = Kfull(bc,bc);
                 ff_bc = ff(bc);
                 deltaf = ff_bc/norm(Fext(bc));
             end
             Bn_m1 = inv(K_bc);
         else
             if displacementControl
                 ff_bc = ff;
                 ff_bc(bcInd) = 0; % prescribed increment was applied in the first iteration only
                 freeInd = setdiff(1:totalDofs,bcInd);
                 forceScale = max(norm(Fe(freeInd))+norm(Fc(freeInd)),1);
                 deltaf = ff_bc(freeInd)/forceScale;
                 Reaction = ff(bcInd);
             else
                 ff_bc = ff(bc);
                 deltaf = ff_bc/norm(Fext(bc));
             end

             zn = ff_bc - ff_bc_old;
             s = u_bc_old;
             denom = s' * Bn_m1 * zn;
             Bn_m1 = Bn_m1 + (s - Bn_m1*zn) * s' * Bn_m1 ./ denom;
         end

         u_bc = -Bn_m1*ff_bc;
         ff_bc_old = ff_bc;
         u_bc_old = u_bc;
