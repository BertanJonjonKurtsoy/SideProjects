%% STEP 19 — Coupled PINN: distinguish heat-source and CN-temperature residuals
% Assignment PDF: heat PDE has Res_heat_source; CN update has Res_temperature.
% PURPOSE: Validate two-residual parameter identification using controlled,
% SYNTHETIC temperature data with KNOWN planted residuals. This is NOT a
% recovery of physical PDMS residuals from the nine measured crater depths.
%
% Why do a synthetic test first? Both unknown residuals enter the same
% discrete temperature balance. Without restrictions or extra measurements,
% they can trade off exactly; nine terminal depths cannot distinguish them.
% For this validation ONLY, each residual has a declared fixed shape,
% leaving two scalar, dimensionless amplitudes to learn.
%
% Model at each 50 ns EXPORTED step:
% T^(j+1)-T^j = D*dt/2*(L T^(j+1)+L T^j) + dt*S_known
%                 + dt*aH*heatBasis(z) + aT*closureBasis(z,t)
% S_known, heatBasis have units K/s; closureBasis has units K PER STEP.
% No pulse-resolved heating/ablation is modeled in this validation.
%
% Requires MATLAB with Deep Learning Toolbox and fdtd_temperature_data.mat.
% Produces: step19_coupled_PINN_validation.mat and four PNG plots.
clear; clc; close all;
rng(19,'twister');
assert(isfile('fdtd_temperature_data.mat'), ...
    'Place fdtd_temperature_data.mat in your Current Folder.');
A = load('fdtd_temperature_data.mat');
required={'z_m','timeSamples_s','Dtrue_m2s','energies_J','T0', ...
          'rho0','Cp','R','PRR','alpha','spotD'};
for k=1:numel(required)
    assert(isfield(A,required{k}),'Missing field: %s',required{k});
end
z=double(A.z_m(:)); times=double(A.timeSamples_s(:)');
nZ=numel(z); nT=numel(times);
assert(nZ>=20 && nT>=20,'FDTD grid is unexpectedly small.');
dz=mean(diff(z)); dt=mean(diff(times)); L=z(end)-z(1);
assert(max(abs(diff(z)-dz))<1e-9*dz,'Nonuniform depth grid');
assert(max(abs(diff(times)-dt))<1e-9*dt,'Nonuniform time grid');
D=double(A.Dtrue_m2s); T0=double(A.T0); Tend=times(end);
Tscale=300;       % K: fixed scale for normalized network output
x=z/L; tau=times/Tend; dx=dz/L; dtau=dt/Tend;
E=double(A.energies_J(end));

%% 1. Build a controlled synthetic thermal field using CN and TWO residuals
% Constant density is deliberately used for a transparent source during
% this synthetic test; earlier temperature-dependent baseline is unchanged.
rho=double(A.rho0); Cp=double(A.Cp);
spotArea_cm2=pi*(double(A.spotD)/2)^2;
zcm=100*z;
Sknown=(1-double(A.R))*E*double(A.PRR)/spotArea_cm2 ...
       *double(A.alpha)*exp(-double(A.alpha)*zcm)/(rho*Cp);
Sknown(end)=0;

% Known basis functions: declared assumptions, NOT inferred material laws.
heatBasis_Ks=1.0e8*exp(-z/5e-6);  % localized extra heating, K/s
heatBasis_Ks(end)=0;
closureBasis_K=zeros(nZ,nT-1);
for j=1:nT-1
    midTau=(tau(j)+tau(j+1))/2;
    closureBasis_K(:,j)=(1-x).^2.*sin(pi*midTau).^2; % K per saved step
end
closureBasis_K(end,:)=0;

% Synthetic "answers" planted intentionally for architecture validation.
aH_true=0.35;
aT_true=0.30;

one=ones(nZ,1);
Lap=spdiags([one -2*one one],[-1 0 1],nZ,nZ);
Lap(1,2)=2;            % zero-flux top boundary
Lap(end,:)=0;          % fixed bottom temperature
mu=D*dt/(2*dz^2);
M=speye(nZ)-mu*Lap;
N=speye(nZ)+mu*Lap;
M(end,:)=0; M(end,end)=1; N(end,:)=0;
solveM=decomposition(M,'lu');
Tsynthetic=zeros(nZ,nT);
Tsynthetic(:,1)=T0;
for j=1:nT-1
    rhs=N*Tsynthetic(:,j) + dt*(Sknown+aH_true*heatBasis_Ks) ...
        + aT_true*closureBasis_K(:,j);
    rhs(end)=T0;
    Tsynthetic(:,j+1)=solveM\rhs;
end
assert(all(isfinite(Tsynthetic(:))),'Synthetic CN simulation failed.');
U=(Tsynthetic-T0)/Tscale;

%% 2. Independent check: TWO coefficients are recoverable under THESE bases
% This is not the PINN estimate. It checks basis identifiability/data units.
Y=[];H=[];Q=[];
for j=1:nT-1
    old=Tsynthetic(2:end-1,j);
    nxt=Tsynthetic(2:end-1,j+1);
    lOld=(Tsynthetic(1:end-2,j)-2*old+Tsynthetic(3:end,j));
    lNew=(Tsynthetic(1:end-2,j+1)-2*nxt+Tsynthetic(3:end,j+1));
    Y=[Y; nxt-old-mu*(lOld+lNew)-dt*Sknown(2:end-1)]; %#ok<AGROW>
    H=[H; dt*heatBasis_Ks(2:end-1)]; %#ok<AGROW>
    Q=[Q; closureBasis_K(2:end-1,j)]; %#ok<AGROW>
end
B=[H Q];
coefCheck=B\Y;
condBasis=cond(B);
fprintf('\n===== STEP 19: COUPLED PINN — SYNTHETIC RESIDUAL TEST =====\n');
fprintf('Controlled 73 mJ averaged-source CN simulation, %.1f us total\n',Tend*1e6);
fprintf('Grid: %d depth x %d time, saved dt = %.1f ns\n',nZ,nT,dt*1e9);
fprintf('KNOWN planted source amplitude aH = %.4f\n',aH_true);
fprintf('KNOWN planted closure amplitude aT = %.4f\n',aT_true);
fprintf('Direct CN check: aH %.6f, aT %.6f; basis cond %.2f\n', ...
    coefCheck(1),coefCheck(2),condBasis);

%% 3. Coupled PINN: one temperature net + two TRAINABLE residual amplitudes
layers=[
    featureInputLayer(2,'Normalization','none','Name','input')
    fullyConnectedLayer(48,'Name','fc1')
    tanhLayer('Name','tanh1')
    fullyConnectedLayer(48,'Name','fc2')
    tanhLayer('Name','tanh2')
    fullyConnectedLayer(48,'Name','fc3')
    tanhLayer('Name','tanh3')
    fullyConnectedLayer(1,'Name','temperature')];
net=dlnetwork(layers);
aH=dlarray(0.05);
aT=dlarray(0.05);

maxIters=2400;
nData=240; nPhys=160; nBC=48;
netLR=1e-3; coefLR=3e-3;
avgN=[];avgSqN=[];avgH=[];avgSqH=[];avgT=[];avgSqT=[];
lossHistory=nan(maxIters,1);
aH_history=nan(maxIters,1);aT_history=nan(maxIters,1);
nearZ=min(nZ-1,35);
heldOutTimes=5:5:nT;
trainTimes=setdiff(2:nT,heldOutTimes);

fprintf('Training coupled PINN (2400 iterations; synthetic validation)...\n');
tic;
for iter=1:maxIters
    % Supervised synthetic temperature samples (some near the heated top).
    iD=randi(nZ,1,nData);
    nNear=round(0.7*nData);
    iD(1:nNear)=randi(nearZ,1,nNear);
    jD=trainTimes(randi(numel(trainTimes),1,nData));
    XD=dlarray([reshape(x(iD),1,[]);reshape(tau(jD),1,[])],'CB');
    UD=dlarray(reshape(U(sub2ind([nZ nT],iD,jD)),1,[]),'CB');

    % Six CN points per collocation: L,C,R at old and new saved times.
    iP=randi([2 nZ-1],1,nPhys);
    nPNear=round(0.7*nPhys);
    iP(1:nPNear)=randi([2 nearZ],1,nPNear);
    jP=randi([2 nT-1],1,nPhys);
    xc=reshape(x(iP),1,[]);
    oldTau=reshape(tau(jP),1,[]);
    newTau=reshape(tau(jP+1),1,[]);
    XP=dlarray([[xc;oldTau], [reshape(x(iP-1),1,[]);oldTau], ...
       [reshape(x(iP+1),1,[]);oldTau], [xc;newTau], ...
       [reshape(x(iP-1),1,[]);newTau], ...
       [reshape(x(iP+1),1,[]);newTau]],'CB');

    src=dlarray(reshape(Sknown(iP),1,[]),'CB');
    heat=dlarray(reshape(heatBasis_Ks(iP),1,[]),'CB');
    closeIdx=sub2ind([nZ nT-1],iP,jP);
    cl=dlarray(reshape(closureBasis_K(closeIdx),1,[]),'CB');
    xBC=linspace(0,1,nBC);
    Xinit=dlarray([xBC;zeros(1,nBC)],'CB');
    tauBC=linspace(0,1,nBC);
    Xbottom=dlarray([ones(1,nBC);tauBC],'CB');

    [loss,gNet,gH,gT]=dlfeval(@coupledLoss,net,aH,aT, ...
        XD,UD,XP,src,heat,cl,Xinit,Xbottom,nPhys, ...
        dx,dtau,Tend,Tscale,D,L);
    [net,avgN,avgSqN]=adamupdate(net,gNet,avgN,avgSqN,iter,netLR);
    [aH,avgH,avgSqH]=adamupdate(aH,gH,avgH,avgSqH,iter,coefLR);
    [aT,avgT,avgSqT]=adamupdate(aT,gT,avgT,avgSqT,iter,coefLR);
    lossHistory(iter)=double(extractdata(loss));
    aH_history(iter)=double(extractdata(aH));
    aT_history(iter)=double(extractdata(aT));
    if ~isfinite(lossHistory(iter))
        error('Loss diverged. Please send the iteration number.');
    end
    if iter==1 || mod(iter,400)==0
        fprintf('Iter %4d | loss %.4g | source amp %.4f | closure amp %.4f\n', ...
            iter,lossHistory(iter),aH_history(iter),aT_history(iter));
    end
end
runtime_s=toc;
aH_est=aH_history(end);aT_est=aT_history(end);

[xH,tH]=ndgrid(x,tau(heldOutTimes));
XH=dlarray([xH(:)';tH(:)'],'CB');
predU=double(extractdata(forward(net,XH)));
trueU=U(:,heldOutTimes);
heldOutRMSE_K=sqrt(mean((Tscale*predU(:)-Tscale*trueU(:)).^2));

fprintf('\n===== STEP 19: COUPLED PINN RESULTS =====\n');
fprintf('Planted heat-source amplitude:    %.4f\n',aH_true);
fprintf('PINN estimated source amplitude:  %.4f\n',aH_est);
fprintf('Planted temperature-step amplitude:   %.4f\n',aT_true);
fprintf('PINN estimated temperature amplitude: %.4f\n',aT_est);
fprintf('Held-out synthetic temperature RMSE:  %.3f K\n',heldOutRMSE_K);
fprintf('Training runtime: %.1f seconds\n',runtime_s);
fprintf('Estimated heat residual at surface: %.3e K/s\n',aH_est*heatBasis_Ks(1));
fprintf('Estimated closure residual at mid-time/surface: %.3f K per saved step\n', ...
    aT_est*closureBasis_K(1,round((nT-1)/2)));
fprintf('IMPORTANT: This recovered SYNTHETIC amplitudes given chosen shapes.\n');
fprintf('It does NOT identify actual PDMS residuals from 9 depth values.\n');

%% 4. Graphs: learnable amplitudes, loss, temperature field
figure('Name','Step 19: coupled residual amplitudes');
plot(aH_history,'LineWidth',1.5);hold on;
plot(aT_history,'LineWidth',1.5);
yline(aH_true,'k--','True heat-source amplitude');
yline(aT_true,'k:','True temperature amplitude');hold off;
xlabel('Training iteration');ylabel('Dimensionless amplitude');grid on;
title('Coupled PINN: two constrained synthetic residual coefficients');
legend('PINN heat-source','PINN temperature closure', ...
    'True heat-source','True temperature closure','Location','best');
saveas(gcf,'step19_residual_amplitudes.png');

figure('Name','Step 19: loss curve');
semilogy(lossHistory,'LineWidth',1.5);grid on;
xlabel('Training iteration');ylabel('Weighted loss');
title('Coupled PINN training: synthetic two-residual validation');
saveas(gcf,'step19_coupled_loss.png');

jPlot=heldOutTimes(round(numel(heldOutTimes)*0.65));
XPLOT=dlarray([x';repmat(tau(jPlot),1,nZ)],'CB');
Uplot=double(extractdata(forward(net,XPLOT)));
figure('Name','Step 19: held-out temperature');
plot(z*1e6,T0+Tscale*Uplot(:),'LineWidth',1.7);hold on;
plot(z*1e6,Tsynthetic(:,jPlot),'k--','LineWidth',1.7);hold off;
xlabel('Depth (micrometers)');ylabel('Temperature (K)');grid on;
title(sprintf('Held-out synthetic temperatures at %.2f us',times(jPlot)*1e6));
legend('Coupled PINN','Synthetic CN reference','Location','best');
saveas(gcf,'step19_temperature_validation.png');

%% The learned fields are basis shape * fitted amplitude (synthetic only).
plotMid=round((nT-1)/2);
heatResidual_est_Ks=aH_est*heatBasis_Ks;
tempClosure_est_Kstep=aT_est*closureBasis_K(:,plotMid);
figure('Name','Step 19: learned synthetic residual profiles');
yyaxis left; plot(z*1e6,heatResidual_est_Ks,'LineWidth',1.5);
ylabel('Heat-source correction / (rho Cp), K/s');
yyaxis right; plot(z*1e6,tempClosure_est_Kstep,'LineWidth',1.5);
ylabel('CN temperature correction, K per saved step');
xlabel('Depth (micrometers)');grid on;
title('Estimated residual field shapes — synthetic validation only');
saveas(gcf,'step19_synthetic_residual_profiles.png');

save('step19_coupled_PINN_validation.mat','aH_true','aT_true', ...
    'aH_est','aT_est','aH_history','aT_history','lossHistory', ...
    'heldOutRMSE_K','runtime_s','condBasis','coefCheck', ...
    'z','times','Tsynthetic','heatBasis_Ks','closureBasis_K', ...
    'D','E','dt','dz','Tscale','net', ...
     'heatResidual_est_Ks','tempClosure_est_Kstep');
fprintf('Saved step19_coupled_PINN_validation.mat and 4 PNG figures.\n');

%% Local loss: both residuals are coupled to SAME learned T through CN PDE.
function [total,gN,gH,gT]=coupledLoss(net,aH,aT, XD,UD,XP,src,heat,cl, ...
                               Xinit,Xbottom,nP,dx,dtau,Tend,Tscale,D,L)
    out=forward(net,XD);
    Ldata=mean((out-UD).^2,'all');
    V=forward(net,XP);  % 6 concatenated nP-sized outputs
    c0=V(1:nP); l0=V(nP+1:2*nP); r0=V(2*nP+1:3*nP);
    c1=V(3*nP+1:4*nP); l1=V(4*nP+1:5*nP); r1=V(5*nP+1:6*nP);
    lap0=(l0-2*c0+r0)/(dx^2);
    lap1=(l1-2*c1+r1)/(dx^2);
    % Normalized PDE rate, consistent with CN and residual units:
    % u_tau - D*Tend/L^2*u_xx - Tend/Tscale*(S + aH*heat)
    %                           - aT*cl/(Tscale*dtau) = 0.
    beta=D*Tend/(L^2);
    pde=(c1-c0)/dtau-0.5*beta*(lap0+lap1) ...
        -(Tend/Tscale)*(src+aH*heat)-aT*cl/(Tscale*dtau);
    Lphysics=mean(pde.^2,'all');
    Lbc=mean(forward(net,Xinit).^2,'all')+ ...
        mean(forward(net,Xbottom).^2,'all');
    % Data and physics together constrain the temperature + both amplitudes.
    total=8*Ldata + 0.03*Lphysics + 2*Lbc;
    [gN,gH,gT]=dlgradient(total,net.Learnables,aH,aT);
end