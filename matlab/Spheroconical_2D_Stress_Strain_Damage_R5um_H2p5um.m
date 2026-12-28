%% SPHEROCONICAL INDENTATION: 2D AXISYMMETRIC STRESS, STRAIN & FRACTURE INITIATION
% Revised from Hertzian_2D_Stress_Strain_Damage.m
% Rigid sphero-conical indenter, displacement-controlled contact, 2D (r,z).
% NO external toolboxes required (MATLAB R2020a or newer).
%
% VERY IMPORTANT: This is a SMALL-STRAIN, LINEAR-ELASTIC, FRICTIONLESS
% REFERENCE MODEL with a penalty approximation for unilateral normal contact.
% At h/R=0.5, finite deformation/plasticity may be significant. Validate
% contact stresses against a geometrically nonlinear/elastoplastic FE model
% before quantitative interpretation.
%
% The computed fracture index is a LOCAL, FLAW-BASED INITIATION PROXY,
% NOT evolving irreversible material damage or a propagated cone crack.
% Loading rate does not appear: any linear/power-law displacement history
% giving the same endpoint produces the same quasi-static result.
%
% Output files (saved beside this MATLAB script or in current directory):
%   Spheroconical_2D_Maps.png
%   Spheroconical_Critical_Region.png
%   Spheroconical_2D_Field_Data.csv
%   Spheroconical_Load_Depth.csv
%
clear; clc; close all;

%% 1. EDITABLE INPUTS (SI units)
Es          = 150e9;         % Young's modulus of specimen, Pa (EXAMPLE)
nu          = 0.22;          % Poisson's ratio of specimen (EXAMPLE)
Rtip        = 5e-6;          % Spherical apex radius, m (USER INPUT)
hmax        = 2.5e-6;        % Maximum prescribed vertical depth, m (USER INPUT)
alphaDeg    = 70.3;          % Cone SEMI-ANGLE from axis, deg (ASSUMED)
KIc         = 1.0e6;         % Mode-I toughness, Pa*sqrt(m) (EXAMPLE)
c0          = 0.10e-6;       % Characteristic tensile flaw length, m (EXAMPLE)
Yflaw       = 1.12;          % Effective crack geometry factor (EXAMPLE)
nSteps      = 10;            % Incremental prescribed-displacement steps
penaltyFact = 15;            % Contact penalty factor; check penetration

% Mesh: 0..Rnear with fine elements; outer mesh graded to 50 um.
Rnear = 12e-6; Rdomain = 50e-6;
Znear = 10e-6; Zdomain = 50e-6;
NrNear= 68; NrFar = 45;
NzNear= 58; NzFar = 42;

assert(Es>0 && nu>-1 && nu<0.5 && Rtip>0 && hmax>0);
assert(alphaDeg>0 && alphaDeg<90 && KIc>0 && c0>0 && Yflaw>0);
assert(nSteps>=1 && penaltyFact>0);
alpha = alphaDeg*pi/180;
rt = Rtip*cos(alpha);                % radius of spherical/conical junction
zt = Rtip*(1-sin(alpha));          % height of junction above apex
fprintf('\n--- RIGID SPHEROCONICAL INDENTER ---\n');
fprintf('Apex sphere radius   = %.3f um\n',Rtip*1e6);
fprintf('Cone semi-angle      = %.2f degrees (ASSUMED)\n',alphaDeg);
fprintf('Spherical cap height = %.3f um\n',zt*1e6);
fprintf('Join radius          = %.3f um\n',rt*1e6);
fprintf('Prescribed max depth = %.3f um\n',hmax*1e6);
fprintf('Depth / apex radius  = %.3f\n',hmax/Rtip);
fprintf('Local flaw threshold = %.3f GPa\n', ...
    KIc/(Yflaw*sqrt(pi*c0))/1e9);

%% 2. AXISYMMETRIC Q4 MESH (r >= 0, z >= 0; z POSITIVE DOWN)
r1 = linspace(0,Rnear,NrNear+1);
r2 = Rnear+(Rdomain-Rnear)*linspace(0,1,NrFar+1).^1.35;
rNodes = [r1 r2(2:end)];
z1 = linspace(0,Znear,NzNear+1);
z2 = Znear+(Zdomain-Znear)*linspace(0,1,NzFar+1).^1.35;
zNodes = [z1 z2(2:end)];
Nr = numel(rNodes)-1; Nz = numel(zNodes)-1;
nrn = Nr+1; nzn = Nz+1; nNodes = nrn*nzn;
nElem = Nr*Nz; ndof = 2*nNodes;

lambda = Es*nu/((1+nu)*(1-2*nu));
mu = Es/(2*(1+nu));
% order [eps_rr, eps_zz, eps_theta, gamma_rz]
D = [lambda+2*mu lambda lambda 0;
     lambda lambda+2*mu lambda 0;
     lambda lambda lambda+2*mu 0;
     0 0 0 mu];

%% 3. FORM LINEAR ELASTIC STIFFNESS MATRIX ONCE
I = zeros(64*nElem,1); J=I; V=I;
q = [-1,1]/sqrt(3); ind=0;
fprintf('Assembling %d elements, %d unknowns...\n',nElem,ndof);
for j=1:Nz
    for i=1:Nr
        n1=(j-1)*nrn+i; n2=n1+1; n4=j*nrn+i; n3=n4+1;
        nodes=[n1 n2 n3 n4];
        edof=reshape([2*nodes-1;2*nodes],1,8);
        Ke=zeros(8,8);
        for iq=1:2
            for jq=1:2
                [B,rgp,jac] = axB(rNodes(i),rNodes(i+1), ...
                    zNodes(j),zNodes(j+1),q(iq),q(jq));
                Ke = Ke + (B'*D*B)*(2*pi*rgp*jac);
            end
        end
        [ii,jj]=ndgrid(edof,edof);
        ids=ind+(1:64); I(ids)=ii(:); J(ids)=jj(:); V(ids)=Ke(:);
        ind=ind+64;
    end
end
K=sparse(I,J,V,ndof,ndof); K=(K+K')/2;
clear I J V;

%% 4. BOUNDARY CONDITIONS
% Axis ur = 0; bottom uz = 0; far right ur = 0.
% No displacement is imposed on specimen top: rigid punch moves downward.
axisNodes=(0:Nz)*nrn+1;
outerNodes=(1:Nz+1)*nrn;
bottomNodes=Nz*nrn+(1:nrn);
fixed=unique([2*axisNodes-1, 2*outerNodes-1, 2*bottomNodes]);
free=true(ndof,1); free(fixed)=false;
Kff=K(free,free);

% Top surface nodes are 1:nrn; contact ring-area quadrature weights.
topNodes=1:nrn;
radialDofs=2*topNodes-1;
verticalDofs=2*topNodes;
wRing=zeros(nrn,1);
for i=1:Nr
    rlo=rNodes(i); dr=rNodes(i+1)-rlo;
    wRing(i)  = wRing(i)  + 2*pi*dr*(rlo/2+dr/6);
    wRing(i+1)= wRing(i+1)+ 2*pi*dr*(rlo/2+dr/3);
end

% Contact penalty: units Pa/m; check converged peak overclosure.
penalty = penaltyFact*Es/(zNodes(2)-zNodes(1));
u=zeros(ndof,1);
loadDepth=zeros(nSteps,3); % [h, vertical force, max penetration]

%% 5. INCREMENTAL DISPLACEMENT-CONTROLLED FRICTIONLESS CONTACT
% Gap at a top node is g = h - profile(r + ur) - uz.
% Contact occurs only if g > 0. The elastic body is pushed in both radial
% and axial directions by the indenter-normal reaction.
% Profile normals are evaluated at the current (r + ur) position.
% Gauss-Newton penalty tangent + backtracking line search.
for step=1:nSteps
    h=hmax*step/nSteps;
    for it=1:35
        [Fc,Kc,energyC,contact,gap] = contactForce(u,h,rNodes,wRing, ...
            Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,true);
        res=K*u-Fc;
        relRes=norm(res(free))/max(norm(Fc(free)),1e-12);
        if relRes<1e-7, break; end
        du=zeros(ndof,1);
        du(free)=-(Kff+Kc(free,free))\res(free);
        Eold=0.5*(u'*(K*u))+energyC;
        gradDot=res(free)'*du(free);
        scale=1;
        accepted=false;
        for ls=1:20
            uTrial=u+scale*du;
            [~,~,trialContactEnergy] = contactForce(uTrial,h,rNodes,wRing, ...
                Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,false);
            Enew=0.5*(uTrial'*(K*uTrial))+trialContactEnergy;
            if Enew <= Eold+1e-4*scale*gradDot
                u=uTrial; accepted=true; break;
            end
            scale=scale/2;
        end
        if ~accepted
            warning('Line search failed at step %d iteration %d.',step,it);
            break;
        end
    end
    [Fc,~,~,contact,gap] = contactForce(u,h,rNodes,wRing, ...
        Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,false);
    P=sum(Fc(verticalDofs)); % total *vertical* indenter reaction, N
    maxGap=max([0;gap]);
    loadDepth(step,1:3)=[h P maxGap];
    fprintf('Step %2d/%d: h=%5.3f um, P=%9.3f mN, overclosure=%7.4f nm, iter=%2d\n', ...
        step,nSteps,h*1e6,P*1e3,maxGap*1e9,it);
    if it>=35
        warning('Contact iterations did not converge at step %d.',step);
    end
end

% Final contact area and pressure; note penalty is approximate.
[currentProfile,~,~]=tipProfile(max(0,rNodes(:)+u(radialDofs)), ...
        Rtip,alpha,rt,zt);
gap=hmax-currentProfile-u(verticalDofs);
contact=gap>0;
contactRadius=max([0; rNodes(contact)']); % reference-radius contact extent
pressure=penalty*max(gap,0);
P=sum(Fc(verticalDofs));
reactionVector=K*u-Fc;
Fbottom=sum(reactionVector(2*bottomNodes));
fprintf('\nFinal contact radius (reference) = %.3f um\n',contactRadius*1e6);
fprintf('Final vertical force            = %.4f mN\n',P*1e3);
fprintf('Bottom vertical reaction        = %.4f mN (upward = negative)\n',Fbottom*1e3);
fprintf('Vertical force imbalance       = %.5f %%\n', ...
   100*abs(P+Fbottom)/max(abs(P),eps));
fprintf('Maximum penalty penetration     = %.4f nm\n',max(max(gap),0)*1e9);

%% 6. RECOVER STRESS / STRAIN FIELDS AT ELEMENT CENTRES
sigRR=zeros(Nz,Nr); sigZZ=sigRR; sigTT=sigRR; tauRZ=sigRR;
sig1=sigRR; eps1=sigRR; epsZZ=sigRR;
surfaceRR=zeros(1,Nr);
for j=1:Nz
  for i=1:Nr
    n1=(j-1)*nrn+i; n2=n1+1; n4=j*nrn+i; n3=n4+1;
    nodes=[n1 n2 n3 n4];
    edof=reshape([2*nodes-1;2*nodes],1,8);
    ue=u(edof);
    [B,~,~]=axB(rNodes(i),rNodes(i+1),zNodes(j),zNodes(j+1),0,0);
    e=B*ue; s=D*e;
    sigRR(j,i)=s(1); sigZZ(j,i)=s(2); sigTT(j,i)=s(3);
    tauRZ(j,i)=s(4); epsZZ(j,i)=e(2);
    mSigma=(s(1)+s(2))/2+sqrt(((s(1)-s(2))/2)^2+s(4)^2);
    sig1(j,i)=max(mSigma,s(3));
    mEps=(e(1)+e(2))/2+sqrt(((e(1)-e(2))/2)^2+(e(4)/2)^2);
    eps1(j,i)=max(mEps,e(3));
    if j==1
       [Bs,~,~]=axB(rNodes(i),rNodes(i+1),zNodes(j),zNodes(j+1),0,-1);
       ss=D*(Bs*ue);
       surfaceRR(i)=ss(1);
    end
  end
end
rCenters=0.5*(rNodes(1:end-1)+rNodes(2:end));
zCenters=0.5*(zNodes(1:end-1)+zNodes(2:end));
[RC,ZC]=meshgrid(rCenters*1e6,zCenters*1e6);

%% 7. CRITICAL DAMAGE-INITIATION INDEX (NOT AN EVOLVED DAMAGE FIELD)
% For hypothetical tensile flaws throughout the solid:
% K_est(r,z) = Yflaw*max(sigma_1(r,z),0)*sqrt(pi*c0).
% D_crit = [K_est/KIc]^2. Values >= 1 indicate a *possible* critical site.
% Valid only as a LOCAL proxy if stress varies little over the flaw and
% flaw orientation/geometry is consistent with the chosen Y factor.
K_est=Yflaw*max(sig1,0)*sqrt(pi*c0);
Dcrit=(K_est/KIc).^2;
critical2D=Dcrit>=1;

% For RING-CRACK initiation in brittle surfaces, a vertical radial-plane
% surface flaw is opened by positive radial surface stress sigma_rr(r,0).
% Check only OUTSIDE the active contact region.
Dsurf=(Yflaw*max(surfaceRR,0)*sqrt(pi*c0)/KIc).^2;
ringCandidates=(rCenters>contactRadius) & (Dsurf>=1);
if any(ringCandidates)
    firstRing=find(ringCandidates,1,'first');
    ringRadius=rCenters(firstRing);
else
    ringRadius=NaN;
end

[maxD,maxIdx]=max(Dcrit(:));
[jMax,iMax]=ind2sub(size(Dcrit),maxIdx);
fprintf('Peak principal tensile stress  = %.3f GPa\n',max(sig1(:))/1e9);
fprintf('Peak maximum principal strain  = %.3f (dimensionless)\n',max(eps1(:)));
if max(abs(eps1(:))) > 0.02
    warning('Strain exceeds 2%%: small-strain elastic assumptions may be inaccurate.');
end
fprintf('Peak local initiation index    = %.3f (threshold 1)\n',maxD);
fprintf('Max index location             = (%.2f, %.2f) um\n', ...
     rCenters(iMax)*1e6,zCenters(jMax)*1e6);
if isnan(ringRadius)
    fprintf('No outside-contact RING flaw meets assumed threshold.\n');
else
    fprintf('First possible ring flaw at    = r = %.3f um\n',ringRadius*1e6);
end

%% 8. SIX 2D MAPS
fig1=figure('Color','w','Position',[50 50 1500 830]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
nexttile; fieldPlot(RC,ZC,sigRR/1e9,'Radial stress \sigma_{rr} (GPa)',contactRadius);
nexttile; fieldPlot(RC,ZC,sigZZ/1e9,'Axial stress \sigma_{zz} (GPa)',contactRadius);
nexttile; fieldPlot(RC,ZC,sig1/1e9,'Principal tensile stress \sigma_1 (GPa)',contactRadius);
nexttile; fieldPlot(RC,ZC,epsZZ,'Axial strain \epsilon_{zz}',contactRadius);
nexttile; fieldPlot(RC,ZC,eps1,'Max principal strain \epsilon_1',contactRadius);
nexttile; fieldPlot(RC,ZC,Dcrit,'Fracture-initiation index D_{crit}',contactRadius);
if any(critical2D(:)) && any(~critical2D(:))
    hold on; contour(RC,ZC,Dcrit,[1 1],'w','LineWidth',1.5);
end
sgtitle(sprintf('SPHEROCONICAL TIP: R=%.1f um, h=%.1f um, alpha=%.1f deg, P=%.3f mN', ...
    Rtip*1e6,hmax*1e6,alphaDeg,P*1e3));
exportgraphics(fig1,'Spheroconical_2D_Maps.png','Resolution',180);

%% 9. CRITICAL REGION + CONTACT PROFILE / SURFACE STRESS
fig2=figure('Color','w','Position',[60 60 1350 470]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile;
fieldPlot(RC,ZC,double(critical2D),'Critical initiation sites (D >= 1)',contactRadius);
colormap(gca,[0.93 0.95 0.98; 0.83 0.15 0.12]);
caxis([0 1]);
nexttile;
plot(rCenters*1e6,surfaceRR/1e9,'b-','LineWidth',1.6);hold on;
xline(contactRadius*1e6,'k--','Contact edge');
if ~isnan(ringRadius), xline(ringRadius*1e6,'r:','Ring criterion');end
xlabel('Surface radius r (um)');ylabel('\sigma_{rr}(r,0) (GPa)');
xlim([0 15]);grid on;title('Surface radial stress / ring criterion');
nexttile;
plot(rNodes*1e6,pressure/1e9,'LineWidth',1.8);hold on;
xline(rt*1e6,'r:','Cap-cone junction');
xline(contactRadius*1e6,'k--','Contact edge');
xlim([0 15]);xlabel('r (um)');ylabel('Penalty pressure (GPa)');
title('Sphero-conical contact pressure');grid on;
sgtitle('Fracture-initiation map, surface ring criterion and contact pressure');
exportgraphics(fig2,'Spheroconical_Critical_Region.png','Resolution',180);

%% 10. EXPORT (ELEMENT-CENTRE FIELDS + LOAD-DEPTH HISTORY)
T=table(RC(:),ZC(:),sigRR(:)/1e9,sigZZ(:)/1e9, ...
    sigTT(:)/1e9,tauRZ(:)/1e9,sig1(:)/1e9,epsZZ(:),eps1(:), ...
    Dcrit(:),critical2D(:), 'VariableNames', ...
    {'r_um','z_um','sigma_rr_GPa','sigma_zz_GPa','sigma_theta_GPa', ...
    'tau_rz_GPa','sigma1_GPa','epsilon_zz','epsilon1', ...
    'fracture_initiation_index','critical_region'});
writetable(T,'Spheroconical_2D_Field_Data.csv');
Tdepth=table(loadDepth(:,1)*1e6,loadDepth(:,2)*1e3, ...
    loadDepth(:,3)*1e9, 'VariableNames', ...
    {'depth_um','vertical_force_mN','max_penetration_nm'});
writetable(Tdepth,'Spheroconical_Load_Depth.csv');
fprintf('\nSaved all figures and CSV files.\n');

%% ------------------------ LOCAL FUNCTIONS ----------------------------
function [height,slope,curvature]=tipProfile(r,R,alpha,rt,zt)
    r=max(r,0);
    height=zeros(size(r)); slope=height; curvature=height;
    onCap=r<=rt;
    rc=r(onCap);
    q=sqrt(max(R^2-rc.^2,eps(R)^2));
    height(onCap)=R-q;
    slope(onCap)=rc./q;
    curvature(onCap)=R^2./(q.^3);
    ro=r(~onCap);
    height(~onCap)=zt+(ro-rt)/tan(alpha);
    slope(~onCap)=1/tan(alpha);
    curvature(~onCap)=0;
end

function [F,Kc,Econt,active,gap]=contactForce(u,h,rNodes,wRing, ...
                  R,alpha,rt,zt,kc,ndof,rd,zd,makeTangent)
    if nargin<13, makeTangent=true; end
    rCurrent=rNodes(:)+u(rd);
    [shape,slope]=tipProfile(rCurrent,R,alpha,rt,zt);
    gap=h-shape-u(zd);
    gplus=max(gap,0);
    active=gplus>0;
    fac=kc*wRing(:).*gplus;
    F=zeros(ndof,1);
    F(rd)=fac.*slope;
    F(zd)=fac;
    Econt=0.5*kc*sum(wRing(:).*gplus.^2);
    if makeTangent
        rr=rd(active); zz=zd(active);
        k=kc*wRing(active); n=slope(active);
        row=[rr;rr;zz;zz];
        col=[rr;zz;rr;zz];
        val=[k.*n.^2;k.*n;k.*n;k];
        Kc=sparse(row,col,val,ndof,ndof);
    else
        Kc=[];
    end
end

function [B,rgp,jac]=axB(rl,rh,zl,zh,xi,eta)
    N=0.25*[(1-xi)*(1-eta);(1+xi)*(1-eta); ...
             (1+xi)*(1+eta);(1-xi)*(1+eta)];
    dNxi=0.25*[-(1-eta);1-eta;1+eta;-(1+eta)];
    dNeta=0.25*[-(1-xi);-(1+xi);1+xi;1-xi];
    dr=rh-rl;dz=zh-zl;
    dNr=(2/dr)*dNxi;dNz=(2/dz)*dNeta;
    rgp=N'*[rl;rh;rh;rl];jac=dr*dz/4;
    B=zeros(4,8);
    B(1,1:2:8)=dNr';
    B(2,2:2:8)=dNz';
    B(3,1:2:8)=(N/rgp)';
    B(4,1:2:8)=dNz';
    B(4,2:2:8)=dNr';
end

function fieldPlot(RC,ZC,A,name,contactRadius)
    contourf(RC,ZC,A,25,'LineStyle','none');
    axis equal;set(gca,'YDir','reverse');
    xlim([0 15]);ylim([0 12]);
    hold on;
    plot([0 contactRadius]*1e6,[0 0],'k-','LineWidth',3);
    xlabel('Radius (um)');ylabel('Depth (um)');
    title(name,'Interpreter','tex');colorbar;
end
