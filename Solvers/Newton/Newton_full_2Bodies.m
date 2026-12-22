function [u_bc,deltaf,Gap,ContactVariable] = Newton_full_2Bodies(Body1,Body2,ContactType,ContactVariable,ContactFiniteDiference,Fext)
         
         bc = [Body1.bc Body2.bc];

         % Elastic forces
         [Ke1,Fe1] = InnerForce(Body1);    
         [Ke2,Fe2] = InnerForce(Body2);


         if IsLagrangeContact(ContactType)
             % the multipliers are kept in ContactVariable between the iterations
             if nargout < 4
                 error('Contact type "%s" needs the 4th output: [u_bc,deltaf,Gap,ContactVariable] = Newton_full_2Bodies(...)',ContactType);
             end
             Ke = blkdiag(full(Ke1),full(Ke2));
             [u,deltaf,Gap,ContactVariable] = LagrangeStep({Body1,Body2},ContactType,ContactVariable,Ke,[Fe1;Fe2],Fext,norm(Fext(bc)));
             u_bc = u(bc);
             return
         end

         % Contact forces
         [Kc,Fc,Gap] = Contact(Body1,Body2,ContactType,ContactVariable,ContactFiniteDiference);
         
         % Assemblance
         Fe = [Fe1; Fe2];
         Ke = [Ke1 zeros(Body1.TotalDofs,Body2.TotalDofs);
               zeros(Body2.TotalDofs,Body1.TotalDofs) Ke2];   
         % Fc is the contact force acting on the bodies and Kc = dFc/dq
         % (all contact paths), so K = dff/dq = Ke - Kc.
         K = Ke - Kc;
         ff =  Fe - Fext - Fc; % Fc as external force

         % Calculations
         K_bc = K(bc,bc); 
         ff_bc = ff(bc);
         deltaf=ff_bc/norm(Fext(bc));         
         u_bc = Solving(K_bc,ff_bc); 

