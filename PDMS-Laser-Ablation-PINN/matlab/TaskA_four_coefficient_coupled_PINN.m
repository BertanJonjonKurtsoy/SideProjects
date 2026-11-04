%% TASK A — Four-coefficient coupled PINN (CONTROLLED SYNTHETIC VALIDATION)
% Extends Steps 19-21: one shared neural temperature field, TWO heat-source
% coefficients and TWO Crank-Nicolson temperature-closure coefficients.
%
% IMPORTANT: This is an architecture / parameter-recovery experiment using
% SYNTHETIC temperatures and predeclared residual shapes. It DOES NOT infer
% four actual PDMS material properties from experimental crater depths.
%
% Required: fdtd_temperature_data.mat (exported previously).
% Optional: step21_refined_coupled_PINN.mat (warm-start temperature network).
% Toolboxes: MATLAB Deep Learning Toolbox.
%
% Discrete heat balance on each 50 ns exported step, in K:
%   T(j+1)-T(j) = mu*[lapT(j+1)+lapT(j)] + dt*Sknown
%                 + aH1*(dt*H1) + aH2*(dt*H2)
%                 + aT1*Q1 + aT2*Q2
% where mu=D*dt/(2*dz^2), H1/H2 have units K/s, and Q1/Q2 K per step.
% Four scalar coefficients are fitted JOINTLY with a shared temperature net.
%
% Output: taskA_four_coefficients_results.mat, .csv, four PNG figures.

clear; clc; close all;
rng(42,'twister');
assert(isfile('fdtd_temperature_data.mat'), ...
    'Missing fdtd_temperature_data.mat in MATLAB Current Folder.');
A=load('fdtd_temperature_data.mat');
required={'z_m','timeSamples_s','Dtrue_m2s','energies_J','T0', ...
    'rho0','Cp','R','PRR','alpha','spotD'};
for k=1:numel(required)
    assert(isfield(A,required{k}), 'Export missing field: %s',required{k});
end

%% 1. Reuse Step 19 thermal parameters and define four distinct residual bases
z=double(A.z_m(:)); time=double(A.timeSamples_s(:)');
nZ=numel(z);nT=numel(time);
assert(nZ>=20 && nT>=20,'Insufficient exported grid data.');
dz=mean(diff(z));dt=mean(diff(time));
assert(max(abs(diff(z)-dz))<dz*1e-8,'Nonuniform spatial grid.');
assert(max(abs(diff(time)-dt))<dt*1e-8,'Nonuniform time grid.');
D=double(A.Dtrue_m2s);T0=double(A.T0);Tscale=300;
L=z(end)-z(1); x=z/L; tau=time/time(end);
E=double(A.energies_J(end)); % 73 mJ condition only, no overlap
rho=double(A.rho0);Cp=double(A.Cp);
spotArea_cm2=pi*(double(A.spotD)/2)^2;
Sknown=(1-double(A.R))*E*double(A.PRR)/spotArea_cm2 ...
    *double(A.alpha).*exp(-double(A.alpha)*100*z)/(rho*Cp);
Sknown(end)=0;

% Each column of the CN basis matrix corresponds to ONE independent effect.
% The HEAT source is K/s; the TEMPERATURE closure is K per saved step.
tMid=(tau(1:end-1)+tau(2:end))/2; % 1 x (nT-1)
H1_Ks=repmat(1.0e8*exp(-z/(5e-6)),1,nT-1);
H2_Ks=(4.0e7*exp(-z/(18e-6))) * ...
    (0.2+0.8*sin(2*pi*tMid).^2);
Q1_K=(1-x).^2 * sin(pi*tMid).^2;
Q2_K=(1-x).^3 * cos(2*pi*tMid);
H1_Ks(end,:)=0;H2_Ks(end,:)=0;
Q1_K(end,:)=0;Q2_K(end,:)=0;

% Explicit planted truth; ALL FOUR differ from at least one warm-start value.
truth=[0.28;0.20;0.21;-0.16];
labels={'aH1';'aH2';'aT1';'aT2'};

% Direct basis check measures identifiability UNDER THESE FIXED SHAPES.
B=[reshape(dt*H1_Ks(2:end-1,:),[],1), ...
   reshape(dt*H2_Ks(2:end-1,:),[],1), ...
   reshape(Q1_K(2:end-1,:),[],1), ...
   reshape(Q2_K(2:end-1,:),[],1)];
basisRank=rank(B);basisCond=cond(B);
assert(basisRank==4,'Residual basis is not full-rank: cannot distinguish four coefficients.');
fprintf('\n===== TASK A: FOUR-COEFFICIENT COUPLED PINN =====\n');
fprintf('Controlled synthetic case: %.0f mJ, %.1f us; %d depths x %d times\n', ...
    E*1000,time(end)*1e6,nZ,nT);
fprintf('Residual basis rank: %d/4; condition number: %.2f\n',basisRank,basisCond);

%% 2. Generate KNOWN synthetic reference using Crank-Nicolson
mu=D*dt/(2*dz^2);
one=ones(nZ,1);
Lap=spdiags([one -2*one one],[-1 0 1],nZ,nZ);
Lap(1,2)=2;Lap(end,:)=0;
M=speye(nZ)-mu*Lap;N=speye(nZ)+mu*Lap;
M(end,:)=0;M(end,end)=1;N(end,:)=0;
solveM=decomposition(M,'lu');
Tref=zeros(nZ,nT);Tref(:,1)=T0;
for j=1:nT-1
    residualK=truth(1)*dt*H1_Ks(:,j)+truth(2)*dt*H2_Ks(:,j) ...
       +truth(3)*Q1_K(:,j)+truth(4)*Q2_K(:,j);
    rhs=N*Tref(:,j)+dt*Sknown+residualK;
    rhs(end)=T0;
    Tref(:,j+1)=solveM\rhs;
end
assert(all(isfinite(Tref(:))),'Synthetic solver failed.');
U=(Tref-T0)/Tscale;

% Independent full-data discrete check; NOT a PINN estimate or a held-out test.
Y=zeros((nZ-2)*(nT-1),1);
for j=1:nT-1
    old=Tref(2:end-1,j);nxt=Tref(2:end-1,j+1);
    lapOld=Tref(1:end-2,j)-2*old+Tref(3:end,j);
    lapNew=Tref(1:end-2,j+1)-2*nxt+Tref(3:end,j+1);
    rows=(j-1)*(nZ-2)+(1:nZ-2);
    Y(rows)=nxt-old-mu*(lapOld+lapNew)-dt*Sknown(2:end-1);
end
% B columns were vectorized in column-major time order, matching Y above.
directCoeffs=B\Y;
fprintf('Independent CN recovery: [%.5f %.5f %.5f %.5f]\n',directCoeffs);

%% 3. Shared temperature network, jointly trained four-coefficient vector
warmStart=false;
if isfile('step21_refined_coupled_PINN.mat')
    Prev=load('step21_refined_coupled_PINN.mat');
    if isfield(Prev,'net') && isa(Prev.net,'dlnetwork')
        net=Prev.net;
        warmStart=true;
    end
end
if ~warmStart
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
end
if warmStart && isfield(Prev,'aH_est') && isfield(Prev,'aT_est')
    a=dlarray([double(Prev.aH_est); 0.05; double(Prev.aT_est); 0.05]);
else
    a=dlarray([0.08;0.08;0.08;0.08]);
end
fprintf('Temperature network warm-started from Step 21: %s\n',string(warmStart));
fprintf('Starting coefficients: [%.4f %.4f %.4f %.4f]\n',double(extractdata(a)));

% Hold out EVERY fifth time frame FROM ALL supervised and teacher losses.
heldOutTimes=5:5:nT;
trainTimes=setdiff(2:nT,heldOutTimes);
validSteps=setdiff(1:nT-1,unique([heldOutTimes,heldOutTimes-1]));
assert(~isempty(validSteps),'Insufficient training steps.');
nearZ=min(nZ-1,35);
maxIters=2000;nData=320;nPhys=160;nTeacher=280;nBC=48;
netLR=4e-4;coefLR=2e-3;
avgN=[];avgSqN=[];avgA=[];avgSqA=[];
lossHistory=nan(maxIters,1);
coefficientHistory=nan(maxIters,4);

fprintf('Training four coefficients JOINTLY for %d iterations...\n',maxIters);
tic;
for iter=1:maxIters
    % Synthetic temperature observations: train frames ONLY.
    iD=randi(nZ,1,nData);
    nNear=round(0.7*nData);
    iD(1:nNear)=randi(nearZ,1,nNear);
    jD=trainTimes(randi(numel(trainTimes),1,nData));
    XD=dlarray([reshape(x(iD),1,[]);reshape(tau(jD),1,[])],'CB');
    UD=dlarray(reshape(U(sub2ind([nZ nT],iD,jD)),1,[]),'CB');

    % CN residual evaluated on NETWORK-predicted temperatures (coupling).
    iP=randi([2 nZ-1],1,nPhys);
    iP(1:round(0.7*nPhys))=randi([2 nearZ],1,round(0.7*nPhys));
    jP=validSteps(randi(numel(validSteps),1,nPhys));
    XP=makeSixPoints(x,tau,iP,jP);
    srcP=dlarray(reshape(dt*Sknown(iP),1,[]),'CB');
    idxP=sub2ind([nZ nT-1],iP,jP);
    HP=dlarray([reshape(dt*H1_Ks(idxP),1,[]); ...
                reshape(dt*H2_Ks(idxP),1,[]); ...
                reshape(Q1_K(idxP),1,[]); ...
                reshape(Q2_K(idxP),1,[])],'CB');

    % Teacher-forced CN constraints using synthetic TRAIN frames ONLY.
    iQ=randi([2 nZ-1],1,nTeacher);
    iQ(1:round(0.7*nTeacher))=randi([2 nearZ],1,round(0.7*nTeacher));
    jQ=validSteps(randi(numel(validSteps),1,nTeacher));
    idOld=sub2ind([nZ nT],iQ,jQ);idNew=sub2ind([nZ nT],iQ,jQ+1);
    lapOld=Tref(sub2ind([nZ nT],iQ-1,jQ))-2*Tref(idOld) ...
        +Tref(sub2ind([nZ nT],iQ+1,jQ));
    lapNew=Tref(sub2ind([nZ nT],iQ-1,jQ+1))-2*Tref(idNew) ...
        +Tref(sub2ind([nZ nT],iQ+1,jQ+1));
    obsCN=reshape(Tref(idNew)-Tref(idOld)-mu*(lapOld+lapNew),1,[]) ...
        -reshape(dt*Sknown(iQ),1,[]);
    idxQ=sub2ind([nZ nT-1],iQ,jQ);
    HQ=[reshape(dt*H1_Ks(idxQ),1,[]); ...
        reshape(dt*H2_Ks(idxQ),1,[]); ...
        reshape(Q1_K(idxQ),1,[]); ...
        reshape(Q2_K(idxQ),1,[])];
    assert(isequal(size(obsCN),[1 nTeacher]) ...
        && isequal(size(HQ),[4 nTeacher]) ...
        && isequal(size(HP),[4 nPhys]), ...
        'CN sample arrays must have matched dimensions.');
    obsCN=dlarray(obsCN,'CB');HQ=dlarray(HQ,'CB');

    xb=linspace(0,1,nBC);tb=linspace(0,1,nBC);
    Xinitial=dlarray([xb;zeros(1,nBC)],'CB');
    Xbottom=dlarray([ones(1,nBC);tb],'CB');
    [loss,gNet,gA]=dlfeval(@fourCoeffLoss,net,a,XD,UD,XP,srcP,HP, ...
        obsCN,HQ,Xinitial,Xbottom,nPhys,mu,Tscale);

    if iter<=850
        mult=1;
    elseif iter<=1550
        mult=0.5;
    else
        mult=0.2;
    end
    [net,avgN,avgSqN]=adamupdate(net,gNet,avgN,avgSqN,iter,netLR*mult);
    [a,avgA,avgSqA]=adamupdate(a,gA,avgA,avgSqA,iter,coefLR*mult);
    lossHistory(iter)=double(extractdata(loss));
    coefficientHistory(iter,:)=reshape(double(extractdata(a)),1,4);
    assert(isfinite(lossHistory(iter)), 'Training diverged at iteration %d.',iter);
    if iter==1 || mod(iter,400)==0
        v=coefficientHistory(iter,:);
        fprintf('Iter %4d | loss %.5g | aH1 %.4f aH2 %.4f aT1 %.4f aT2 %.4f\n', ...
            iter,lossHistory(iter),v);
    end
end
runtime_s=toc;
est=coefficientHistory(end,:)';
errorPct=100*abs(est-truth)./abs(truth);

% Evaluate withheld synthetic time frames (never supervised during training).
[xH,tH]=ndgrid(x,tau(heldOutTimes));
XH=dlarray([xH(:)';tH(:)'],'CB');
UH=double(extractdata(forward(net,XH)));
trueHold=U(:,heldOutTimes);
heldOutRMSE_K=sqrt(mean((Tscale*UH(:)-Tscale*trueHold(:)).^2));

fprintf('\n===== TASK A: FOUR-COEFFICIENT RESULTS =====\n');
fprintf('Parameter   Planted     PINN estimate    Relative error (%%)\n');
for k=1:4
    fprintf('%-8s   %+8.5f     %+11.5f       %8.3f\n', ...
        labels{k},truth(k),est(k),errorPct(k));
end
fprintf('Direct CN reference: [%.5f %.5f %.5f %.5f] (not PINN)\n',directCoeffs);
fprintf('Held-out synthetic temperature RMSE: %.3f K\n',heldOutRMSE_K);
fprintf('Training runtime: %.1f seconds\n',runtime_s);
fprintf('Basis rank %d/4; condition number %.2f\n',basisRank,basisCond);
fprintf('CAUTION: Synthetic planted coefficients, not real PDMS parameters.\n');
fprintf('CAUTION: Observation-assisted CN uses exact TRAIN snapshots; do not\n');
fprintf('claim parameter recovery is based only on the learned temperature.\n');

%% 4. Results and figures
summaryTable=table(labels,truth,est,errorPct, ...
    'VariableNames',{'Coefficient','Planted','PINNEstimate','RelativeError_pct'});
writetable(summaryTable,'taskA_four_coefficients_summary.csv');

figure('Name','Task A: four coefficient recovery');
bar([truth est]);
set(gca,'XTick',1:4,'XTickLabel',labels);ylabel('Amplitude (dimensionless)');
legend('Planted synthetic','Coupled PINN','Location','best');grid on;
title('Four-parameter coupled PINN: synthetic identification');
saveas(gcf,'taskA_four_coefficients_bar.png');

figure('Name','Task A: parameter convergence');
plot(coefficientHistory,'LineWidth',1.25);hold on;
for k=1:4
    yline(truth(k),'--','HandleVisibility','off');
end
hold off;grid on;
xlabel('Training iteration');ylabel('Amplitude (dimensionless)');
legend(labels,'Location','best');
title('Joint training of four residual coefficients');
saveas(gcf,'taskA_four_coefficients_history.png');

figure('Name','Task A: training loss');
semilogy(lossHistory,'LineWidth',1.4);grid on;
xlabel('Training iteration');ylabel('Weighted loss');
title('Coupled temperature + four-coefficient training');
saveas(gcf,'taskA_four_coefficients_loss.png');

jPlot=heldOutTimes(round(0.65*numel(heldOutTimes)));
XPlot=dlarray([x';repmat(tau(jPlot),1,nZ)],'CB');
UP=double(extractdata(forward(net,XPlot)));
figure('Name','Task A: held-out temperature');
plot(z*1e6,T0+Tscale*UP(:),'LineWidth',1.6);hold on;
plot(z*1e6,Tref(:,jPlot),'k--','LineWidth',1.6);hold off;
xlabel('Depth (micrometers)');ylabel('Temperature (K)');grid on;
title(sprintf('Held-out synthetic temperature at %.2f microseconds',time(jPlot)*1e6));
legend('Coupled PINN','Synthetic CN reference','Location','best');
saveas(gcf,'taskA_four_coefficients_temperature.png');

save('taskA_four_coefficients_results.mat','net','truth','est','errorPct', ...
    'summaryTable','heldOutRMSE_K','runtime_s','basisRank','basisCond', ...
    'directCoeffs','coefficientHistory','lossHistory','heldOutTimes', ...
    'warmStart','z','time','Tref','H1_Ks','H2_Ks','Q1_K','Q2_K');
fprintf('Saved taskA_four_coefficients_results.mat, .csv, and four PNG figures.\n');

%% Local helper functions (supported at end of MATLAB scripts)
function XP=makeSixPoints(x,tau,i,j)
    xc=reshape(x(i),1,[]);
    xm=reshape(x(i-1),1,[]);xp=reshape(x(i+1),1,[]);
    t0=reshape(tau(j),1,[]);t1=reshape(tau(j+1),1,[]);
    XP=dlarray([[xc;t0],[xm;t0],[xp;t0],[xc;t1],[xm;t1],[xp;t1]],'CB');
end

function [loss,gNet,gA]=fourCoeffLoss(net,a,XD,UD,XP,srcP,HP, ...
                       obsCN,HQ,Xinitial,Xbottom,nP,mu,Tscale)
    Udata=forward(net,XD);
    Ldata=mean((Udata-UD).^2,'all');
    V=forward(net,XP);
    c0=V(1:nP);l0=V(nP+1:2*nP);r0=V(2*nP+1:3*nP);
    c1=V(3*nP+1:4*nP);l1=V(4*nP+1:5*nP);r1=V(5*nP+1:6*nP);
    lap0=l0-2*c0+r0;lap1=l1-2*c1+r1;
    % Use explicit per-column multiplications to avoid broadcast ambiguity.
    modelP=a(1)*HP(1,:) + a(2)*HP(2,:) ...
          +a(3)*HP(3,:) + a(4)*HP(4,:);
    physicsK=Tscale*(c1-c0-mu*(lap0+lap1)) - srcP-modelP;
    Lphysics=mean((physicsK/Tscale).^2,'all');
    modelQ=a(1)*HQ(1,:) + a(2)*HQ(2,:) ...
          +a(3)*HQ(3,:) + a(4)*HQ(4,:);
    Lteacher=mean((obsCN-modelQ).^2,'all');
    Lboundary=mean(forward(net,Xinitial).^2,'all') ...
             +mean(forward(net,Xbottom).^2,'all');
    loss=20*Ldata + 10*Lphysics + 5*Lteacher + 2*Lboundary;
    [gNet,gA]=dlgradient(loss,net.Learnables,a);
end