function [u_bc,deltaf,Gap,GapMax,Reaction,ff_bc,ContactVariable] = Newton_full_3Bodies(ii,Body1,Body2,Body3,ContactType,ContactVariable,ContactFiniteDiference,Fext,AppliedDisp,bcInd)

         % Body.q and Body.u have to be numeric, symbols are kept in Body.qSym and Body.uSym
         CheckNumericState(Body1); CheckNumericState(Body2); CheckNumericState(Body3);

         bc = [Body1.bc Body2.bc Body3.bc];
         n1 = Body1.TotalDofs;
         n2 = Body2.TotalDofs;
         n3 = Body3.TotalDofs;

         if IsLagrangeContact(ContactType)
             % the multipliers are kept in ContactVariable between the iterations
             if nargout < 7
                 error('Contact type "%s" needs the 7th output of Newton_full_3Bodies (ContactVariable).',ContactType);
             end
             [Ke1,Fe1] = InnerForce(Body1);
             [Ke2,Fe2] = InnerForce(Body2);
             [Ke3,Fe3] = InnerForce(Body3);
             Prescribed = nargin >= 9;
             if ~Prescribed
                 AppliedDisp = [];
                 bcInd = [];
             end
             [u_bc,deltaf,GapAll,ContactVariable,ff] = LagrangeStep({Body1,Body2,Body3},ContactType,ContactVariable, ...
                 blkdiag(full(Ke1),full(Ke2),full(Ke3)),[Fe1;Fe2;Fe3],Fext,1,AppliedDisp(:));
             Gap = GapAll.Total;
             GapMax.gap = GapAll.Maximum;
             Reaction = ff(bcInd);
             ff_bc = ff;
             if ~Prescribed % same outputs as below
                 ff_bc = ff(bc);
                 u_bc = u_bc(bc);
             end
             return
         end

         % Contact forces
         Body1.ContactRole = "slave";
         Body2.ContactRole = "master";
         [Kc1,Fc1,Gap1] = ContactNumeric(Body1,Body2,ContactType,ContactVariable,ContactFiniteDiference);
         Fc1_extend = [Fc1; zeros(n3,1)];
         Kc1_extend = [Kc1 zeros(n1+n2,n3);
                       zeros(n3,n1+n2+n3)];

         Body3.ContactRole = "slave";
         Body2.ContactRole = "master";
         [Kc2,Fc2,Gap2] = ContactNumeric(Body2,Body3,ContactType,ContactVariable,ContactFiniteDiference);
         Fc2_extend = [zeros(n1,1); Fc2];
         Kc2_extend = [zeros(n1,n1+n2+n3);
                       zeros(n2+n3,n1) Kc2];

         Body1.ContactRole = "slave";
         Body3.ContactRole = "master";
         [Kc3,Fc3,Gap3] = ContactNumeric(Body1,Body3,ContactType,ContactVariable,ContactFiniteDiference);
         idx13 = [1:n1, n1+n2+(1:n3)];
         Kc3_extend = zeros(n1+n2+n3);
         Kc3_extend(idx13,idx13) = Kc3;
         Fc3_extend = zeros(n1+n2+n3,1);
         Fc3_extend(idx13) = Fc3;

         Fc = Fc1_extend + Fc2_extend + Fc3_extend;
         Kc = Kc1_extend + Kc2_extend + Kc3_extend;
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

         % Elastic forces
         [Ke1,Fe1] = InnerForce(Body1);
         [Ke2,Fe2] = InnerForce(Body2);
         [Ke3,Fe3] = InnerForce(Body3);
         Fe = [Fe1; Fe2; Fe3];
         Ke = [Ke1 zeros(n1,n2+n3);
               zeros(n2,n1) Ke2 zeros(n2,n3);
               zeros(n3,n1+n2) Ke3];

         K = Ke - Kc;
         ff = Fe - Fext - Fc; % Fc as external force

         if nargin >= 9
             AppliedDisp = AppliedDisp(:);

             K_bc = K;
             ff_bc = ff;

             ff_bc=ff+K*AppliedDisp; %modify the whole right-hand side of the system to take into account Dirichlet boundary conditions
             ff_bc(bcInd)=AppliedDisp(bcInd); %put prescribed values of non-uniform Dirichlet boundary conditions into the correspondin
             K_bc = K;
             %put zeros in rows and columns corresponding to specified Dirihlet BC
             K_bc(bcInd,1:(Body1.TotalDofs+Body2.TotalDofs+Body3.TotalDofs))=0;
             K_bc(1:(Body1.TotalDofs+Body2.TotalDofs+Body3.TotalDofs),bcInd)=0;
             %put unity on the main diagonal in the positions corresponding to Dirihlet BC
             bc_lin = sub2ind(size(K),bcInd,bcInd);
             K_bc(bc_lin)=-1;

             % Calculations
             u_bc = Solving(K_bc,ff_bc);

             % Residual of free DOFs
             freeInd = setdiff(1:numel(ff),bcInd);
             forceScale = max(norm(Fe(freeInd)) + norm(Fc(freeInd)),1);
             deltaf = ff_bc(freeInd);

             % Reactions, from the unmodified residual
             Reaction = ff(bcInd);

         else
             K_bc = K(bc,bc);
             ff_bc = ff(bc);
             deltaf = ff_bc;
             u_bc = Solving(K_bc,ff_bc);
             Reaction = [];
         end


function [Kc,Fc,Gap] = ContactNumeric(BodyA,BodyB,ContactType,ContactVariable,ContactFiniteDiference)

         [Kc,Fc,Gap] = Contact(BodyA,BodyB,ContactType,ContactVariable,ContactFiniteDiference);
         Kc = ToDouble(Kc);
         Fc = ToDouble(Fc);
         Gap.Total   = ToDouble(Gap.Total);
         Gap.Maximum = ToDouble(Gap.Maximum);
         if isfield(Gap,'Points')
             Gap.Points = ToDouble(Gap.Points);
         end


function x = ToDouble(x)

         if isa(x,'casadi.DM')
             x = full(x);
         elseif isa(x,'casadi.SX') || isa(x,'casadi.MX')
             error('Newton_full_3Bodies: contact returned a symbolic result; Body.q / Body.u must be numeric.');
         end
         x = double(x);


function CheckNumericState(Body)

         if ~isnumeric(Body.q) || ~isnumeric(Body.u)
             error(['Newton_full_3Bodies: %s.q / %s.u must be numeric (current state). ' ...
                    'Keep CasADi symbols in %s.qSym / %s.uSym.'], Body.Name, Body.Name, Body.Name, Body.Name);
         end
