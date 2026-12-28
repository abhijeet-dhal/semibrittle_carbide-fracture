%% HERTZIAN CONE FRACTURE: reduced-order contact and LEFM model
% Self-contained MATLAB script (R2016b or newer); no special toolbox.
% Uses SI units internally. Intended for brittle, isotropic, linear-elastic
% specimens under frictionless, quasistatic spherical contact.
%
% IMPORTANT: Hertz stresses are for the UNCRACKED specimen. Crack growth
% and near-tip fields are approximate LEFM estimates, NOT the phase-field
% finite-element model of Kindrachuk and Klunker (2020).
clear; clc; close all;

%% 1. INPUT PARAMETERS (replace with measured values)
Es = 150e9;       % Specimen Young's modulus (Pa)
nus = 0.22;       % Specimen Poisson's ratio (-)
Ei = Inf;         % Indenter modulus (Pa); Inf means rigid sphere
nui = 0.30;       % Indenter Poisson's ratio (unused if Ei = Inf)
R = 5.0e-3;       % Sphere radius (m)
KIc = 1.0e6;      % Mode-I toughness (Pa*sqrt(m)) = 1 MPa*sqrt(m)
c0 = 1e-6;      % Initial characteristic surface flaw length (m)
Y = 1.12;         % Approx. crack shape factor; calibrate for ring flaw
beta = 1.05;      % Assumed ring radius r_ring/a >= 1 (near contact edge)
Pmax = 30;       % Max test load (N)
nLoads = 601;      % Number of load increments

% Optional illustrative crack-extension calculation (NOT a validated
% Hertzian cone-crack SIF geometry function):
m = 1.5;          % Assumed stress-decay exponent, calibrate by FE/experiment
cMax = 100e-6;    % Maximum illustrated crack length (m)
cutoff = 1e-6;    % Distance cutoff for displaying crack-tip stress (m)

assert(Es>0 && Ei>0 && R>0 && KIc>0 && c0>0 && Pmax>0);
assert(nus>-1 && nus<0.5 && nui>-1 && nui<0.5);
assert(Y>0 && beta>=1 && cMax>c0 && cutoff>0);

%% 2. EFFECTIVE MODULUS (Pa)
Eeff = 1 / ((1-nus^2)/Es + (1-nui^2)/Ei);

%% 3. LOAD-DEPENDENT HERTZIAN CONTACT QUANTITIES
P = linspace(0,Pmax,nLoads);
Ppos = P(2:end);                         % Avoid division by zero at P=0
a = (3*Ppos*R/(4*Eeff)).^(1/3);         % Contact radius (m)
p0 = 3*Ppos./(2*pi*a.^2);                % Central contact pressure (Pa)
sigmaEdge = (1-2*nus)*Ppos./(2*pi*a.^2);% Max surface radial tension (Pa)
sigmaRing = sigmaEdge/beta^2;           % Surface tension at r=beta*a
KI_initial = Y*sigmaRing*sqrt(pi*c0);   % Initial-flaw SIF (Pa*sqrt(m))

%% 4. FRACTURE INITIATION: SOLVE KI(initial flaw) = KIc
% sigmaRing(P) = C*P^(1/3), so an explicit solution is available.
C = (1-2*nus)/(2*pi*beta^2)*(4*Eeff/(3*R))^(2/3);
sigmaCritical = KIc/(Y*sqrt(pi*c0));  % Critical ring tension (Pa)
Pc = (sigmaCritical/C)^3;               % Critical applied load (N)
ac = (3*Pc*R/(4*Eeff))^(1/3);          % Contact radius at initiation
p0c = 3*Pc/(2*pi*ac^2);                % Peak contact pressure at Pc

fprintf('\n=== HERTZIAN RING-CRACK INITIATION ===\n');
fprintf('Effective modulus               = %.3f GPa\n',Eeff/1e9);
fprintf('Critical tensile stress at ring = %.3f GPa\n',sigmaCritical/1e9);
fprintf('Predicted critical load Pc      = %.3f N\n',Pc);
fprintf('Contact radius at Pc            = %.3f micrometers\n',ac*1e6);
fprintf('Peak pressure at Pc             = %.3f GPa\n',p0c/1e9);
if Pc>Pmax
    fprintf('NOTE: Critical load exceeds plotted range (%.1f N).\n',Pmax);
end

%% 5. RADIAL SURFACE STRESS PROFILE OUTSIDE THE CONTACT
Pview = min(Pmax,max(Pc,eps));
aView = (3*Pview*R/(4*Eeff))^(1/3);
rr = linspace(aView,5*aView,400);     % Outside contact r>=a only
sigmaR = (1-2*nus)*Pview./(2*pi*rr.^2);

%% 6. ILLUSTRATIVE CRACK-EXTENSION DRIVING FORCE
% This geometry function is an ASSUMPTION, not an exact cone-crack SIF:
%   K_I(P,c) = Y*sigmaRing(P)*sqrt(pi*c) / (1+c/a(P))^m * Cnormal
% The normalization makes K_I(P,c0) equal the initial-flaw criterion.
% With changing c/a, true contact-crack interaction requires FE/weight
% functions and a cone angle; do not interpret this as a validated path.
c = linspace(c0,cMax,450);
Pcases = Pc*[1,1.5,2];
Kcurves = zeros(numel(Pcases),numel(c));
for j=1:numel(Pcases)
    Pj = Pcases(j);
    aj = (3*Pj*R/(4*Eeff))^(1/3);
    sigmaJ = C*Pj^(1/3);
    decay = ((1+c0/aj)./(1+c/aj)).^m;
    Kcurves(j,:) = Y*sigmaJ*sqrt(pi*c).*decay;
end

%% 7. REGULARIZED CRACK-TIP STRESS (ILLUSTRATIVE)
% Ahead of a mode-I crack tip, theta=0, LEFM sigma_yy=KI/sqrt(2*pi*r).
% It diverges as r->0: the cutoff is a display/measurement scale only.
Ptip = 1.5*Pc;
atip = (3*Ptip*R/(4*Eeff))^(1/3);
ctip = 20e-6;                           % Example crack length (m)
Ktip = Y*(C*Ptip^(1/3))*sqrt(pi*ctip)* ...
       ((1+c0/atip)/(1+ctip/atip))^m;
rtip = logspace(log10(cutoff),log10(100e-6),300);
sigmaTip = Ktip./sqrt(2*pi*rtip);

%% 8. PLOTS
figure('Color','w','Position',[80 80 1150 780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(Ppos,sigmaRing/1e9,'b-','LineWidth',2); hold on;
yline(sigmaCritical/1e9,'r--','Critical ring stress','LineWidth',1.5);
xline(Pc,'k--','P_c','LineWidth',1.5);
xlabel('Indentation load P (N)'); ylabel('Ring tensile stress (GPa)');
title('1. Elastic contact stress and initiation'); grid on;

nexttile;
plot(rr/aView,sigmaR/1e9,'LineWidth',2);
xline(beta,'k:','Assumed ring position');
xlabel('Normalized surface distance r/a');
ylabel('Radial tensile stress (GPa)');
title(sprintf('2. Outside-contact surface stress at P=%.2f N',Pview));
grid on;

nexttile; hold on;
for j=1:numel(Pcases)
    plot(c*1e6,Kcurves(j,:)/1e6,'LineWidth',2, ...
        'DisplayName',sprintf('P = %.2f N',Pcases(j)));
end
yline(KIc/1e6,'k--','K_{IC}','LineWidth',1.5,'HandleVisibility','off');
xlabel('Assumed crack length c (micrometers)');
ylabel('Estimated K_I (MPa sqrt(m))');
title('3. Illustrative crack-growth driving force');
legend('Location','best'); grid on;

nexttile;
loglog(rtip*1e6,sigmaTip/1e9,'m-','LineWidth',2);
xlabel('Distance ahead of crack tip (micrometers)');
ylabel('Mode-I crack-tip stress (GPa)');
title('4. Near-tip LEFM stress (cutoff dependent)'); grid on;

sgtitle('Hertzian spherical indentation: analytical contact + simplified LEFM');

%% 9. EXPORT TABULATED INITIATION DATA
results = table(Ppos(:),a(:)*1e6,p0(:)/1e9,sigmaRing(:)/1e9, ...
                KI_initial(:)/1e6, ...
    'VariableNames',{'Load_N','ContactRadius_um','Pressure_GPa', ...
                     'RingStress_GPa','InitialFlawKI_MPaSqrtm'});
writetable(results,'Hertzian_Contact_Results.csv');
fprintf('Saved results as Hertzian_Contact_Results.csv\n');
