%% SPHEROCONICAL POWER-LAW / LINEAR INDENTATION COMPARISON
% Single-file MATLAB R2020a+ script, no extra toolboxes.
% R=5 um sphero-conical indenter, final imposed depth=2.5 um.
%
% Cases:
%   (1) linear displacement h=hmax*t/T
%   (2) power-law displacement h=hmax*(t/T)^n
% n=2 makes hdot/sqrt(R*h) constant for ideal shallow SPHERICAL contact.
% It does not ensure hdot/a_FE constant through sphero-conical transition.
%
% A 2D AXISYMMETRIC SMALL-STRAIN Q4 finite-element contact solver is used.
% Optional Kelvin-Voigt bulk viscoelasticity is included ONLY as a simple
% demonstrator; it is off by default. Plasticity and dynamic inertia are
% NOT modeled.
%
% TWO DIFFERENT damage quantities are output:
% Dcrit: instantaneous local flaw-based INITIATION INDEX (threshold 1).
% d_sur: accumulated irreversibly increasing POSTPROCESSED surrogate
%        governed by dd/dt=(1-d)/tau*max(sqrt(Dcrit)-1,0)^p.
% Neither changes FE stiffness: NO SIMULATED CONE CRACK PROPAGATION.
% A scalar empirical rate-dependent initiation threshold can be enabled;
% rate parameters MUST be calibrated, not chosen to force a desired result.
%
% OUTPUTS: Sphero_Rate_*.png, Sphero_Rate_*_history.csv,
% Sphero_Rate_*_fields.csv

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
nSteps      = 30;            % Incremental prescribed-displacement steps
penaltyFact = 15;            % Contact penalty factor; check penetration

% Time and displacement-controlled loading parameters
Tload             = 2.0;      % total loading duration [s], EXAMPLE
powerExponent     = 2.0;      % h=hmax*(t/T)^n; n=2 gives spherical hdot/a=const
refIndentRate     = 0.5;      % reference indentation rate [1/s] for model, EXAMPLE
rateStrengthExp   = 0.0;      % rate sensitivity of INITIATION STRENGTH; 0=OFF
rateFloorRatio    = 0.02;     % protects small rates in empirical threshold
KelvinVoigtTau    = 0.0;      % viscoelastic relaxation time [s]; 0=OFF
incubationTau     = 0.40;     % characteristic time for damage surrogate [s], EXAMPLE
incubationPower   = 2.0;      % exponent in postprocessed irreversible damage law

% WARNING: rateStrengthExp, KelvinVoigtTau, incubationTau are not fitted.
% Keep rateStrengthExp=0 and KelvinVoigtTau=0 for purely elastic comparison.
% Mesh: 0..Rnear with fine elements; outer mesh graded to 50 um.
Rnear = 12e-6; Rdomain = 50e-6;
Znear = 10e-6; Zdomain = 50e-6;
NrNear= 52; NrFar = 30;
NzNear= 44; NzFar = 26;

assert(Es>0 && nu>-1 && nu<0.5 && Rtip>0 && hmax>0);
assert(alphaDeg>0 && alphaDeg<90 && KIc>0 && c0>0 && Yflaw>0);
assert(nSteps>=2 && penaltyFact>0 && Tload>0 && powerExponent>0);
assert(refIndentRate>0 && incubationTau>0 && incubationPower>=1);
assert(KelvinVoigtTau>=0 && rateFloorRatio>0);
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

% Contact penalty, units Pa/m. Monitor overclosure.
penalty=penaltyFact*Es/(zNodes(2)-zNodes(1));

%% 5. TWO DISPLACEMENT-CONTROLLED TESTS (SAME TIP, FINAL DEPTH, DURATION)
caseNames={'Linear','PowerLaw'};
results=cell(1,2);
tGrid=linspace(0,Tload,nSteps+1)';
for caseIdx=1:2
  caseName=caseNames{caseIdx};
  if caseIdx==1
      hGrid=hmax*(tGrid/Tload);
      nLocal=1;
  else
      hGrid=hmax*(tGrid/Tload).^powerExponent;
      nLocal=powerExponent;
  end

  fprintf('\n=== %s displacement loading (%d steps) ===\n',caseName,nSteps);
  u=zeros(ndof,1);
  damage=zeros(Nz,Nr);
  % [t,h,P,a,v,rate_spherical,rate_contact,max_sigma1,max_Dcrit,
  %  max_dSur,max_Dsurf,overclosure]
  history=zeros(nSteps,12);
  contactRadiusPrev=0;
  uLast=zeros(ndof,1);
  fields=[];
  for step=1:nSteps
      ti=tGrid(step+1); tPrev=tGrid(step);
      dt=ti-tPrev;
      h=hGrid(step+1); hPrev=hGrid(step);
      v=(h-hPrev)/dt;
      rateVisc=KelvinVoigtTau/dt;
      % Incremental Kelvin-Voigt FE equilibrium, if enabled:
      % (1+tau/dt) K u - (tau/dt) K uOld - Fcontact(u,h) = 0.
      Kprev=rateVisc*(K*uLast);
      AElastic=(1+rateVisc)*K;
      for it=1:40
          [Fc,Kc,energyC,~,~]=contactForce(u,h,rNodes,wRing, ...
              Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,true);
          res=AElastic*u-Kprev-Fc;
          residual=norm(res(free))/max(norm(Fc(free)),1e-12);
          if residual<1e-7, break; end
          du=zeros(ndof,1);
          du(free)=-(AElastic(free,free)+Kc(free,free))\res(free);
          Eold=0.5*u'*(K*u)+0.5*rateVisc*(u-uLast)'*(K*(u-uLast))+energyC;
          gradDot=res(free)'*du(free);
          scale=1; accepted=false;
          for ls=1:22
              ut=u+scale*du;
              [~,~,eCt]=contactForce(ut,h,rNodes,wRing, ...
                  Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,false);
              Enew=0.5*ut'*(K*ut)+0.5*rateVisc*(ut-uLast)'*(K*(ut-uLast))+eCt;
              if Enew<=Eold+1e-4*scale*gradDot
                  u=ut; accepted=true; break;
              end
              scale=scale/2;
          end
          if ~accepted
              warning('%s step %d: contact line search failed.',caseName,step);
              break;
          end
      end
      if residual>=1e-5
          warning('%s step %d: contact may not have converged (residual %.2g).', ...
              caseName,step,residual);
      end
      [Fc,~,~,contact,gap]=contactForce(u,h,rNodes,wRing, ...
              Rtip,alpha,rt,zt,penalty,ndof,radialDofs,verticalDofs,false);
      P=sum(Fc(verticalDofs));
      if any(contact)
          contactRadius=max(rNodes(contact));
      else
          contactRadius=0;
      end

      % Spherical proxy epsdot=hdot/a_Hertz with a_Hertz=sqrt(R*h).
      % At t=0 both hdot and a vanish in the power-law case; use midpoint.
      tmid=(ti+tPrev)/2;
      hmid=hmax*(tmid/Tload)^nLocal;
      vmid=nLocal*hmax/Tload*(tmid/Tload)^(nLocal-1);
      eRateSpherical=vmid/max(sqrt(Rtip*hmid),1e-12);

      % ACHIEVED proxy rate using computed (not nominal Hertzian) contact.
      % Midpoint finite difference; contact radius defined in reference mesh.
      aMid=max(0.5*(contactRadiusPrev+contactRadius),0.05e-6);
      eRateContact=v/aMid;

      % Recover elastic or optional Kelvin-Voigt stresses and strains.
      fields=recoverFields(u,uLast,rateVisc,rNodes,zNodes,Nr,Nz,nrn,D);
      % Empirical rate-sensitive initiation-strength scaling;
      % rateStrengthExp=0 produces rate-independent toughness.
      thresholdScale=(max(eRateContact/refIndentRate,rateFloorRatio))^rateStrengthExp;
      KIcEffective=KIc*thresholdScale;
      sigmaTensile=max(fields.sig1,0);
      Dcrit=(Yflaw*sqrt(pi*c0)*sigmaTensile/KIcEffective).^2;
      surfaceCrit=(Yflaw*sqrt(pi*c0)*max(fields.surfaceRR,0)/KIcEffective).^2;
      % Postprocessed monotonically growing damage-surrogate field (0..1).
      % No stress degradation or crack propagation is fed back into K.
      drive=max(sqrt(Dcrit)-1,0).^incubationPower;
      damage=1-(1-damage).*exp(-(dt/incubationTau)*drive);

      rCenters=0.5*(rNodes(1:end-1)+rNodes(2:end));
      ringMask=(rCenters>contactRadius);
      if any(ringMask)
          maxRing=max(surfaceCrit(ringMask));
      else
          maxRing=0;
      end
      history(step,:)=[ti,h,P,contactRadius,v,eRateSpherical, ...
          eRateContact,max(fields.sig1(:)),max(Dcrit(:)), ...
          max(damage(:)),maxRing,max([0;gap])];
      fields.Dcrit=Dcrit;
      fields.damage=damage;
      fields.surfCrit=surfaceCrit;
      fields.contactRadius=contactRadius;
      fields.KIcEffective=KIcEffective;
      contactRadiusPrev=contactRadius;
      uLast=u;
      if step==1 || step==nSteps || mod(step,max(1,round(nSteps/5)))==0
          fprintf('%s %2d/%d: h=%.3f um, P=%.2f mN, a=%.2f um, rate_a=%.3g /s, Dmax=%.2f, dmax=%.3f\n', ...
              caseName,step,nSteps,h*1e6,P*1e3,contactRadius*1e6, ...
              eRateContact,max(Dcrit(:)),max(damage(:)));
      end
  end
  results{caseIdx}.name=caseName;
  results{caseIdx}.history=history;
  results{caseIdx}.fields=fields;
  results{caseIdx}.u=u;
  fprintf('%s endpoint: max sigma1 = %.3f GPa, max Dcrit = %.3f, max accumulated surrogate d = %.3f\n', ...
          caseName,max(fields.sig1(:))/1e9,max(fields.Dcrit(:)),max(fields.damage(:)));

  % Write detailed loading-history CSV.
  H=table(history(:,1),history(:,2)*1e6,history(:,3)*1e3, ...
      history(:,4)*1e6,history(:,5)*1e6,history(:,6),history(:,7), ...
      history(:,8)/1e9,history(:,9),history(:,10),history(:,11), ...
      history(:,12)*1e9, ...
      'VariableNames',{'time_s','depth_um','load_mN','contactRadius_um', ...
      'velocity_um_s','hdot_over_sqrtRh_per_s','hdot_over_aContact_per_s', ...
      'maxSigma1_GPa','maxDcrit','maxPostprocessedDamage', ...
      'maxOutsideSurfaceRingIndex','maxOverclosure_nm'});
  writetable(H,['Sphero_Rate_' caseName '_history.csv']);
end

%% 6. COMPARATIVE 2D MAPS AT 2.5 um
rCenters=0.5*(rNodes(1:end-1)+rNodes(2:end));
zCenters=0.5*(zNodes(1:end-1)+zNodes(2:end));
[RC,ZC]=meshgrid(rCenters*1e6,zCenters*1e6);
fig=figure('Color','w','Position',[30 40 1550 900]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
sMin=min([results{1}.fields.sig1(:);results{2}.fields.sig1(:)])/1e9;
sMax=max([results{1}.fields.sig1(:);results{2}.fields.sig1(:)])/1e9;
dMax=max([results{1}.fields.Dcrit(:);results{2}.fields.Dcrit(:)]);
aMax=max([results{1}.fields.damage(:);results{2}.fields.damage(:)]);
for c=1:2
  B=results{c}.fields;
  nexttile(c); fieldPlot(RC,ZC,B.sig1/1e9, ...
      sprintf('%s: principal tensile stress (GPa)',caseNames{c}),B.contactRadius);
  if sMax>sMin, caxis([sMin sMax]); end
  nexttile(c+2); fieldPlot(RC,ZC,B.Dcrit, ...
      sprintf('%s: local initiation index',caseNames{c}),B.contactRadius);
  caxis([0 max(dMax,eps)]);
  hold on;
  if any(B.Dcrit(:)>=1) && any(B.Dcrit(:)<1)
      contour(RC,ZC,B.Dcrit,[1 1],'w','LineWidth',1.4);
  end
  nexttile(c+4); fieldPlot(RC,ZC,B.damage, ...
      sprintf('%s: accumulated surrogate damage',caseNames{c}),B.contactRadius);
  caxis([0 max(aMax,eps)]);
end
sgtitle(sprintf('Sphero-conical radius %.1f um; maximum indentation depth %.1f um', ...
      Rtip*1e6,hmax*1e6));
exportgraphics(fig,'Sphero_Rate_2D_Damage_Comparison.png','Resolution',180);

figStrain=figure('Color','w','Position',[40 40 1140 470]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for c=1:2
  nexttile;
  B=results{c}.fields;
  fieldPlot(RC,ZC,B.eps1, ...
      sprintf('%s: max principal strain',caseNames{c}),B.contactRadius);
end
sgtitle('Maximum principal strain at final 2.5 um depth');
exportgraphics(figStrain,'Sphero_Rate_2D_Strain_Comparison.png','Resolution',180);

%% 7. LOADING HISTORIES, STRAIN RATE, FORCE AND DAMAGE
L=results{1}.history;
Q=results{2}.history;
fig2=figure('Color','w','Position',[50 50 1450 780]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
nexttile;
plot([0;L(:,1)],[0;L(:,2)]*1e6,'LineWidth',1.7);hold on;
plot([0;Q(:,1)],[0;Q(:,2)]*1e6,'LineWidth',1.7);
xlabel('Time (s)');ylabel('Depth (um)');title('Imposed displacement histories');grid on;
legend('Linear','Power law','Location','northwest');
nexttile;
plot(L(:,1),L(:,6),'LineWidth',1.7);hold on;
plot(Q(:,1),Q(:,6),'LineWidth',1.7);
xlabel('Time (s)');ylabel('hdot / sqrt(R h) (1/s)');
title('Nominal spherical indentation rate');grid on;
legend('Linear','Power law','Location','northeast');
nexttile;
plot(L(:,1),L(:,7),'LineWidth',1.7);hold on;
plot(Q(:,1),Q(:,7),'LineWidth',1.7);
xlabel('Time (s)');ylabel('hdot / a_{contact} (1/s)');
title('Achieved proxy rate using FEM contact');grid on;
legend('Linear','Power law','Location','northeast');
nexttile;
plot(L(:,2)*1e6,L(:,3),'LineWidth',1.7);hold on;
plot(Q(:,2)*1e6,Q(:,3),'--','LineWidth',1.7);
xlabel('Depth (um)');ylabel('Force (mN)');title('Force-depth');grid on;
legend('Linear','Power law','Location','northwest');
nexttile;
plot(L(:,2)*1e6,L(:,9),'LineWidth',1.7);hold on;
plot(Q(:,2)*1e6,Q(:,9),'--','LineWidth',1.7);
yline(1,'k:','Initiation threshold');
xlabel('Depth (um)');ylabel('max D_{crit}');title('Initiation index-depth');grid on;
legend('Linear','Power law','Location','northwest');
nexttile;
plot(L(:,2)*1e6,L(:,10),'LineWidth',1.7);hold on;
plot(Q(:,2)*1e6,Q(:,10),'--','LineWidth',1.7);
xlabel('Depth (um)');ylabel('max d_{surrogate}');
title('Accumulated damage surrogate');grid on;
legend('Linear','Power law','Location','northwest');
sgtitle(sprintf('Comparison at T=%.2f s, n=%.2f, rate-strength exponent=%.3g, Kelvin-Voigt tau=%.3g s', ...
   Tload,powerExponent,rateStrengthExp,KelvinVoigtTau));
exportgraphics(fig2,'Sphero_Rate_Load_History_Comparison.png','Resolution',180);

%% 8. ELEMENT-CENTER FIELD DATA FOR BOTH CASES
for c=1:2
  B=results{c}.fields;
  Tfield=table(RC(:),ZC(:),B.sigRR(:)/1e9,B.sigZZ(:)/1e9, ...
      B.sigTT(:)/1e9,B.sig1(:)/1e9,B.eps1(:),B.epsZZ(:), ...
      B.Dcrit(:),B.damage(:),B.Dcrit(:)>=1, ...
      'VariableNames',{'r_um','z_um','sigma_rr_GPa','sigma_zz_GPa', ...
      'sigma_theta_GPa','sigma1_GPa','eps1','epsZZ', ...
      'instantaneous_initiation_index','accumulated_damage_surrogate', ...
      'initiation_threshold_exceeded'});
  writetable(Tfield,['Sphero_Rate_' caseNames{c} '_fields.csv']);
end

fprintf('\n---- IMPORTANT INTERPRETATION ----\n');
fprintf('Power-law n=2 gives constant nominal hdot/sqrt(R h), not constant FEM hdot/a.\n');
if rateStrengthExp==0 && KelvinVoigtTau==0
    fprintf('Mechanical stress and instantaneous Dcrit MUST agree at matched depth (within numerical tolerances).\n');
    fprintf('The accumulated surrogate can differ, because it integrates damage in PHYSICAL TIME.\n');
else
    fprintf('Rate effects ENABLED: calibrate all constants against independent experiments.\n');
end
fprintf('No crack trajectory is solved: d_surrogate does not degrade stiffness.\n');
stressEndDiff=norm(results{1}.fields.sig1-results{2}.fields.sig1,'fro')/ ...
    max(norm(results{1}.fields.sig1,'fro'),eps);
forceEndDiff=abs(L(end,3)-Q(end,3))/max(abs(L(end,3)),eps);
fprintf('Relative endpoint sigma1-field difference = %.3g; force difference = %.3g.\n', ...
    stressEndDiff,forceEndDiff);
if rateStrengthExp==0 && KelvinVoigtTau==0 && ...
        (stressEndDiff>0.02 || forceEndDiff>0.02)
    warning('Rate-independent endpoint results differ >2%%. Refine contact/mesh/step convergence.');
end
fprintf('Saved comparison figures and CSV field/history files.\n');

%% --------------------- LOCAL FUNCTIONS -----------------------
function A=recoverFields(u,uOld,tauOverDt,rNodes,zNodes,Nr,Nz,nrn,C)
A.sigRR=zeros(Nz,Nr);A.sigZZ=A.sigRR;A.sigTT=A.sigRR;
A.sig1=A.sigRR; A.epsZZ=A.sigRR;A.eps1=A.sigRR;
A.surfaceRR=zeros(1,Nr);
for j=1:Nz
  for i=1:Nr
    n1=(j-1)*nrn+i; n2=n1+1; n4=j*nrn+i; n3=n4+1;
    nodes=[n1 n2 n3 n4];
    edof=reshape([2*nodes-1;2*nodes],1,8);
    [B,~,~]=axB(rNodes(i),rNodes(i+1),zNodes(j),zNodes(j+1),0,0);
    strain=B*u(edof);
    % Optional Kelvin-Voigt viscoelastic stress: sig = C*(eps+tau*epsdot).
    strainStar=strain+tauOverDt*B*(u(edof)-uOld(edof));
    s=C*strainStar;
    A.sigRR(j,i)=s(1);A.sigZZ(j,i)=s(2);A.sigTT(j,i)=s(3);
    A.epsZZ(j,i)=strain(2);
    sigP=(s(1)+s(2))/2+sqrt(((s(1)-s(2))/2)^2+s(4)^2);
    A.sig1(j,i)=max(sigP,s(3));
    epsP=(strain(1)+strain(2))/2+sqrt(((strain(1)-strain(2))/2)^2+(strain(4)/2)^2);
    A.eps1(j,i)=max(epsP,strain(3));
    if j==1
      [Bs,~,~]=axB(rNodes(i),rNodes(i+1),zNodes(j),zNodes(j+1),0,-1);
      surfE=Bs*u(edof)+tauOverDt*Bs*(u(edof)-uOld(edof));
      surfS=C*surfE;
      A.surfaceRR(i)=surfS(1);
    end
  end
end
end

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
