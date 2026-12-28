%% HERTZIAN 2-D AXISYMMETRIC STRESS, STRAIN & DAMAGE-INITIATION MAPS
% Self-contained, no PDE/FEA toolboxes. MATLAB R2020a or newer.
% Governing equations: linear-elastic AXISYMMETRIC (r,z) equilibrium.
% Loading: prescribed frictionless HERTZIAN pressure from a spherical contact.
% Fracture: local maximum-principal-tension / initial-flaw LEFM criterion.
%
% IMPORTANT PHYSICAL INTERPRETATION
% - Computed stresses and strains are those in the UNCRACKED elastic body.
% - 'Failure index' / 'critical region' indicate where an assumed flaw could
%   meet K_I >= K_IC. They are NOT evolving phase-field damage or cracks.
% - Contact radius is computed analytically, not by an iterative contact solver.
% - For quantitative crack-growth predictions use contact + cohesive/phase-
%   field FEM, with a mesh-convergence study and measured material properties.
%
% Outputs in current folder:
%  Hertzian_2D_Maps.png
%  Hertzian_Critical_Region.png
%  Hertzian_2D_Field_Data.csv
%
clear; clc; close all;

%% 1. USER INPUTS (all SI units)
Es   = 30150e9;      % Specimen Young's modulus [Pa]
nus  = 0.22;       % Specimen Poisson's ratio [-]
Ei   = Inf;        % Indenter Young's modulus [Pa]; Inf = rigid
nui  = 0.30;       % Indenter Poisson's ratio [-]
R    = 0.005e-3;     % Sphere radius [m]
P    = 0.30;         % Total applied normal force [N]; example above onset
KIc  = 1.0e6;      % Specimen Mode I fracture toughness [Pa*sqrt(m)]
c0   = 1.0e-6;     % Characteristic initial flaw size [m]
Y    = 1.12;       % Assumed flaw-geometry factor [-], must be calibrated
beta = 1.05;       % Illustrative ring location r_ring/a, beta >= 1

% Mesh near the contact is deliberately refined. Change counts for a
% convergence study. These are ELEMENT counts in each segment.
Nr_contact = 36;    % elements within 0 < r < a
Nr_outer   = 100;   % graded elements within a < r < 12a
Nz_near    = 60;    % elements within 0 < z < 1.5a
Nz_deep    = 70;    % elements within 1.5a < z < 12a

assert(Es>0 && R>0 && P>0 && KIc>0 && c0>0 && Y>0);
assert(nus>-1 && nus<0.5 && nui>-1 && nui<0.5);
assert(Ei>0 && beta>=1);

%% 2. HERTZ CONTACT (sphere on an elastic half-space)
Eeff = 1/((1-nus^2)/Es + (1-nui^2)/Ei);
a = (3*P*R/(4*Eeff))^(1/3);      % Contact radius [m]
p0 = 3*P/(2*pi*a^2);             % Peak contact pressure [Pa]
sigmaEdge = (1-2*nus)*P/(2*pi*a^2); % Surface sigma_rr at r=a+ [Pa]
sigmaCrit = KIc/(Y*sqrt(pi*c0)); % Critical tensile stress for assumed flaw
C = (1-2*nus)/(2*pi*beta^2)*(4*Eeff/(3*R))^(2/3);
PcEstimate = (sigmaCrit/C)^3;    % Simple ring initiation estimate [N]

fprintf('\n--- HERTZIAN CONTACT / FLAW MODEL ---\n');
fprintf('Contact radius, a             = %.3f um\n',a*1e6);
fprintf('Peak contact pressure, p0     = %.3f GPa\n',p0/1e9);
fprintf('Surface stress at edge        = %.3f MPa\n',sigmaEdge/1e6);
fprintf('Initial flaw criterion        = %.3f MPa\n',sigmaCrit/1e6);
fprintf('Approximate ring onset load   = %.3f N\n',PcEstimate);

%% 3. GENERATE RECTANGULAR Q4 AXISYMMETRIC FINITE-ELEMENT MESH
% z is positive DOWNWARD; r is radial distance from indentation axis.
rA = linspace(0,a,Nr_contact+1);
rB = a + 11*a*linspace(0,1,Nr_outer+1).^1.45;
rNodes = [rA rB(2:end)];
zA = linspace(0,1.5*a,Nz_near+1);
zB = linspace(1.5*a,12*a,Nz_deep+1);
zNodes = [zA zB(2:end)];

Nr = numel(rNodes)-1;
Nz = numel(zNodes)-1;
nrn = Nr+1;
nzn = Nz+1;
nNodes = nrn*nzn;
nElem = Nr*Nz;
ndof = 2*nNodes;               % DOFs = [ur, uz] at each node

lambda = Es*nus/((1+nus)*(1-2*nus));
mu = Es/(2*(1+nus));
% Constitutive order: [sigma_rr sigma_zz sigma_theta tau_rz].
% Engineering strain order: [eps_rr eps_zz eps_theta gamma_rz].
D = [lambda+2*mu, lambda,       lambda,       0;
     lambda,      lambda+2*mu, lambda,       0;
     lambda,      lambda,       lambda+2*mu, 0;
     0,           0,            0,           mu];

% Assemble K using 2x2 Gauss integration.
I = zeros(64*nElem,1);
J = zeros(64*nElem,1);
V = zeros(64*nElem,1);
idx = 0;
q = [-1 1]/sqrt(3);

fprintf('Assembling %d axisymmetric elements (%d displacement DOFs)...\n', ...
        nElem,ndof);
for j=1:Nz
    zlo = zNodes(j); zhi = zNodes(j+1);
    for i=1:Nr
        rlo = rNodes(i); rhi = rNodes(i+1);
        n1 = (j-1)*nrn+i;
        n2 = n1+1;
        n4 = j*nrn+i;
        n3 = n4+1;
        nodes = [n1 n2 n3 n4];
        edof = reshape([2*nodes-1; 2*nodes],1,8);

        Ke = zeros(8,8);
        for iq=1:2
            for jq=1:2
                [B,rgp,detJ] = getAxisymmetricB( ...
                    rlo,rhi,zlo,zhi,q(iq),q(jq));
                Ke = Ke + (B'*D*B)*(2*pi*rgp*detJ);
            end
        end
        [ii,jj] = ndgrid(edof,edof);
        id = idx+(1:64);
        I(id) = ii(:);
        J(id) = jj(:);
        V(id) = Ke(:);
        idx = idx+64;
    end
end
K = sparse(I,J,V,ndof,ndof);
K = (K+K')/2;  % Remove negligible round-off asymmetry.
clear I J V;

%% 4. HERTZIAN NORMAL TRACTION AT z=0: p(r)=p0*sqrt(1-(r/a)^2)
% Integrate the traction with 4-point Gauss quadrature. Contact-edge a is
% exactly a mesh node so the integration interval never straddles r=a.
F = zeros(ndof,1);
xi4 = [-0.8611363115940526 -0.3399810435848563 ...
        0.3399810435848563  0.8611363115940526];
w4 = [0.3478548451374538 0.6521451548625461 ...
      0.6521451548625461 0.3478548451374538];
for i=1:Nr_contact
    rlo = rNodes(i); rhi = rNodes(i+1);
    dr = rhi-rlo;
    fz = zeros(2,1);
    for g=1:4
        xi = xi4(g);
        rg = (rlo+rhi)/2 + xi*dr/2;
        pg = p0*sqrt(max(0,1-(rg/a)^2));
        Nedge = [(1-xi)/2; (1+xi)/2];
        fz = fz + Nedge*(pg*2*pi*rg*(dr/2)*w4(g));
    end
    F(2*i) = F(2*i) + fz(1);       % downward, +z
    F(2*(i+1)) = F(2*(i+1)) + fz(2);
end
% Correct tiny quadrature error so total applied force is exactly P.
F = F*(P/sum(F));

%% 5. ESSENTIAL BOUNDARY CONDITIONS
% ur=0 at axis (symmetry), uz=0 at bottom, ur=0 at far radial edge.
% Approximate half-space BCs; verify convergence by expanding the domain.
axisNodes = (0:Nz)*nrn+1;
outerNodes = (1:Nz+1)*nrn;
bottomNodes = Nz*nrn+(1:nrn);
fixedDofs = unique([2*axisNodes-1, 2*outerNodes-1, 2*bottomNodes]);
free = true(ndof,1);
free(fixedDofs) = false;

u = zeros(ndof,1);
u(free) = K(free,free)\F(free);
residual = K*u-F;
reaction = sum(residual(2*bottomNodes));
fprintf('Applied force (FE)            = %.6f N\n',sum(F(2:2:end)));
fprintf('Bottom vertical reaction      = %.6f N\n',reaction);

%% 6. CALCULATE ELEMENT-CENTRE STRESSES & STRAINS
% Matrix indices are [depth index j, radial index i].
sigRR   = zeros(Nz,Nr);
sigZZ   = zeros(Nz,Nr);
sigTT   = zeros(Nz,Nr);
tauRZ   = zeros(Nz,Nr);
sig1    = zeros(Nz,Nr);
epsZZ   = zeros(Nz,Nr);
eps1    = zeros(Nz,Nr);
surfaceRR = zeros(1,Nr);

for j=1:Nz
    for i=1:Nr
        rlo = rNodes(i); rhi = rNodes(i+1);
        zlo = zNodes(j); zhi = zNodes(j+1);
        n1 = (j-1)*nrn+i;
        n2 = n1+1;
        n4 = j*nrn+i;
        n3 = n4+1;
        nodes = [n1 n2 n3 n4];
        edof = reshape([2*nodes-1; 2*nodes],1,8);
        ue = u(edof);
        [B,~,~] = getAxisymmetricB(rlo,rhi,zlo,zhi,0,0);
        e = B*ue;
        s = D*e;
        sigRR(j,i) = s(1);
        sigZZ(j,i) = s(2);
        sigTT(j,i) = s(3);
        tauRZ(j,i) = s(4);
        epsZZ(j,i) = e(2);

        % Principal stress in the meridional (r,z) plane, compared against
        % the circumferential (theta) principal stress.
        meridionalSigmaPlus = (s(1)+s(2))/2 + ...
            sqrt(((s(1)-s(2))/2)^2+s(4)^2);
        sig1(j,i) = max(meridionalSigmaPlus,s(3));

        % Convert engineering shear strain gamma_rz to tensor eps_rz.
        meridionalEpsPlus = (e(1)+e(2))/2 + ...
            sqrt(((e(1)-e(2))/2)^2+(e(4)/2)^2);
        eps1(j,i) = max(meridionalEpsPlus,e(3));

        % Surface radial stress, sampled on z=0 at the centre of each
        % first-row surface edge. Outside-contact points can be compared
        % directly with the analytical Hertz solution.
        if j == 1
            [Bsurface,~,~] = getAxisymmetricB(rlo,rhi,zlo,zhi,0,-1);
            ss = D*(Bsurface*ue);
            surfaceRR(i) = ss(1);
        end
    end
end

rCenters = 0.5*(rNodes(1:end-1)+rNodes(2:end));
zCenters = 0.5*(zNodes(1:end-1)+zNodes(2:end));
[RC,ZC] = meshgrid(rCenters*1e6,zCenters*1e6); % micrometers

%% 7. CRITICAL DAMAGE-INITIATION INDEX (NOT PHASE-FIELD DAMAGE)
% A tensile-oriented flaw of effective size c0 is locally critical where
% K_local = Y*max(sigma_1,0)*sqrt(pi*c0) >= K_IC.
% Therefore failureIndex >= 1 indicates the assumed flaw could initiate.
% The index is deliberately NOT clipped to 1, so overload is visible.
sigTensile = max(sig1,0);
Klocal = Y*sigTensile*sqrt(pi*c0);
failureIndex = (Klocal/KIc).^2;
criticalRegion = failureIndex >= 1;

[maxIndex,maxLinIdx] = max(failureIndex(:));
[jMax,iMax] = ind2sub(size(failureIndex),maxLinIdx);
fprintf('Max FE principal stress       = %.3f MPa\n',max(sig1(:))/1e6);
fprintf('Max local fracture index      = %.3f (critical >= 1)\n',maxIndex);
fprintf('Index maximum at r=%.2f um, z=%.2f um\n', ...
    rCenters(iMax)*1e6,zCenters(jMax)*1e6);
fprintf('Critical element fraction     = %.2f %% (mesh-dependent)\n', ...
    100*nnz(criticalRegion)/numel(criticalRegion));

% Relative error of numerical and ideal half-space sigma_rr outside contact
% (not at the singular/contact-edge transition; 1.3a < r < 3a).
compare = rCenters>=1.3*a & rCenters<=3*a;
sigmaAnalytical = (1-2*nus)*P./(2*pi*rCenters(compare).^2);
relError = norm(surfaceRR(compare)-sigmaAnalytical)/norm(sigmaAnalytical);
fprintf('Outer-surface stress L2 error = %.2f %% (1.3a <= r <= 3a)\n', ...
        relError*100);

%% 8. SIX 2D FIELD MAPS
% Both coordinates are displayed in micrometers. The y-axis increases
% downwards, following specimen depth beneath the contact surface.
fig1 = figure('Color','w','Position',[60 60 1450 840]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

nexttile;
plotField(RC,ZC,sigRR/1e6,'Radial stress  \sigma_{rr} (MPa)',a);

nexttile;
plotField(RC,ZC,sigZZ/1e6,'Axial stress  \sigma_{zz} (MPa)',a);

nexttile;
plotField(RC,ZC,sig1/1e6,'Maximum principal stress  \sigma_1 (MPa)',a);

nexttile;
plotField(RC,ZC,epsZZ*1e3,'Axial strain  \epsilon_{zz} (mstrain)',a);

nexttile;
plotField(RC,ZC,eps1*1e3,'Maximum principal strain  \epsilon_1 (mstrain)',a);

nexttile;
plotField(RC,ZC,failureIndex,'Fracture-initiation index  D_{crit}',a);
hold on;
if any(criticalRegion(:)) && any(~criticalRegion(:))
    contour(RC,ZC,failureIndex,[1 1],'w','LineWidth',1.8);
end

sgtitle(sprintf('Hertzian contact: P = %.2f N,  a = %.1f um  |  2D AXISYMMETRIC ELASTIC FIELDS', ...
    P,a*1e6),'FontWeight','bold');
saveas(fig1,'Hertzian_2D_Maps.png');

%% 9. CRITICAL DAMAGE-INITIATION REGION + ANALYTICAL CHECK
fig2 = figure('Color','w','Position',[70 70 1150 480]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
[RE,ZE] = meshgrid(rNodes*1e6,zNodes*1e6);
regionPadded = [double(criticalRegion) double(criticalRegion(:,end)); ...
                double(criticalRegion(end,:)) double(criticalRegion(end,end))];
pcolor(RE,ZE,regionPadded); shading flat;
set(gca,'YDir','reverse'); axis equal tight;
colormap(gca,[0.92 0.94 0.98;0.84 0.13 0.14]);
caxis([0 1]);
cb = colorbar;
cb.Ticks=[0 1];
cb.TickLabels={'Below criterion','Critical'};
xlim([0.75*a*1e6 1.45*a*1e6]); ylim([0 0.35*a*1e6]);
hold on;
plot([0 a]*1e6,[0 0],'k-','LineWidth',4);
xlabel('Radius r (um)'); ylabel('Depth z (um)');
title('Near contact edge: K_{local} >= K_{IC}');

nexttile;
plot(rCenters/a,surfaceRR/1e6,'b-','LineWidth',1.8); hold on;
rExact = linspace(1.001*a,3.5*a,300);
sExact = (1-2*nus)*P./(2*pi*rExact.^2);
plot(rExact/a,sExact/1e6,'k--','LineWidth',1.8);
xline(1,'Color',[0.7 0 0],'LineStyle',':','LineWidth',1.5);
xlim([0 3.5]);
xlabel('Normalized radius r/a'); ylabel('Surface radial stress  \sigma_{rr} (MPa)');
title('Surface stress: FE versus Hertz outside contact');
legend('Axisymmetric FEM (z=0)','Hertz, r>a','Contact edge','Location','best');
grid on;
sgtitle('Fracture-initiation region and elastic stress validation');
saveas(fig2,'Hertzian_Critical_Region.png');

%% 10. EXPORT EVERY ELEMENT-CENTRE FIELD VALUE
% Flattens matrices consistently in MATLAB column-major order.
out = table(RC(:),ZC(:),sigRR(:)/1e6,sigZZ(:)/1e6, ...
    sigTT(:)/1e6,tauRZ(:)/1e6,sig1(:)/1e6, ...
    epsZZ(:),eps1(:),failureIndex(:),logical(criticalRegion(:)), ...
    'VariableNames',{'r_um','z_um','sigma_rr_MPa','sigma_zz_MPa', ...
    'sigma_theta_MPa','tau_rz_MPa','sigma_1_MPa', ...
    'epsilon_zz','epsilon_1','fracture_index','critical_region'});
writetable(out,'Hertzian_2D_Field_Data.csv');

fprintf('\nSaved Hertzian_2D_Maps.png\n');
fprintf('Saved Hertzian_Critical_Region.png\n');
fprintf('Saved Hertzian_2D_Field_Data.csv\n');

%% ------------------------ LOCAL FUNCTIONS -----------------------------
function [B,rgp,detJ] = getAxisymmetricB(rlo,rhi,zlo,zhi,xi,eta)
% 4-node Q4 rectangular axisymmetric element at natural coords (xi,eta).
% Node order: (rlo,zlo), (rhi,zlo), (rhi,zhi), (rlo,zhi).
    N = 0.25*[(1-xi)*(1-eta); (1+xi)*(1-eta); ...
              (1+xi)*(1+eta); (1-xi)*(1+eta)];
    dNxi = 0.25*[-(1-eta); (1-eta); (1+eta); -(1+eta)];
    dNeta = 0.25*[-(1-xi); -(1+xi); (1+xi); (1-xi)];
    dr = rhi-rlo; dz = zhi-zlo;
    dNdr = (2/dr)*dNxi;
    dNdz = (2/dz)*dNeta;
    rgp = N'*[rlo;rhi;rhi;rlo];
    detJ = dr*dz/4;
    B = zeros(4,8);
    B(1,1:2:8) = dNdr';          % epsilon_rr
    B(2,2:2:8) = dNdz';          % epsilon_zz
    B(3,1:2:8) = (N/rgp)';       % epsilon_theta = ur/r
    B(4,1:2:8) = dNdz';          % gamma_rz = ur,z + uz,r
    B(4,2:2:8) = dNdr';
end

function plotField(RC,ZC,A,fieldTitle,a)
    contourf(RC,ZC,A,36,'LineStyle','none');
    set(gca,'YDir','reverse');
    axis equal tight;
    xlim([0 3*a*1e6]);
    ylim([0 2*a*1e6]);
    hold on;
    plot([0 a]*1e6,[0 0],'k-','LineWidth',3);
    title(fieldTitle,'Interpreter','tex');
    xlabel('r (um)'); ylabel('z (um)');
    colorbar;
end
