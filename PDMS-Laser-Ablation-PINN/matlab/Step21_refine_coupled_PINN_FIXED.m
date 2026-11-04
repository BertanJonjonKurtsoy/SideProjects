%% Step 21 - Refine coupled PINN using synthetic observed-temperature CN constraints
% PURPOSE: Investigate Step20's temperature-reconstruction bias and improve
% identification of TWO known, synthetic residual coefficients.
% Warm-starts the saved Step19 dlnetwork; NO restart from scratch.
%
% Adds a discrete CN residual evaluated on SYNTHETIC TRAINING temperature
% observations, while retaining physics consistency of the learned T field.
% This is a HYBRID, observation-assisted, coupled inverse PINN test.
% It is NOT an identification of real PDMS missing physics, nor a fit to the
% nine experimental crater-depths. Planted amplitudes are used only to
% assess accuracy after training, NOT in the training loss.
%
% Input: step19_coupled_PINN_validation.mat + fdtd_temperature_data.mat
% Output: step21_refined_coupled_PINN.mat + three PNG figures.
clear; clc; close all;
rng(21,'twister');
assert(isfile('step19_coupled_PINN_validation.mat'), ...
    'Missing step19_coupled_PINN_validation.mat; run Step19 first.');
assert(isfile('fdtd_temperature_data.mat'), ...
    'Missing fdtd_temperature_data.mat.');
S=load('step19_coupled_PINN_validation.mat');
A=load('fdtd_temperature_data.mat');
needed={'net','z','times','Tsynthetic','heatBasis_Ks','closureBasis_K', ...
        'D','dt','dz','Tscale','E','aH_est','aT_est','aH_true','aT_true'};
for k=1:numel(needed)
    assert(isfield(S,needed{k}),'Missing Step19 result: %s',needed{k});
end
net=S.net;
z=double(S.z(:));times=double(S.times(:)');
nZ=numel(z);nT=numel(times);
Tref=double(S.Tsynthetic);
assert(isequal(size(Tref),[nZ,nT]),'Unexpected synthetic temperature size.');
assert(isequal(size(S.closureBasis_K),[nZ,nT-1]), ...
    'Unexpected closure basis size.');
D=double(S.D);dt=double(S.dt);dz=double(S.dz);
T0=double(A.T0);Tscale=double(S.Tscale);
x=z/(z(end)-z(1));tau=times/times(end);
dx=dz/(z(end)-z(1));dtau=dt/times(end);
U=(Tref-T0)/Tscale;

% Rebuild known (averaged-power) heating as in Step19.
spotArea_cm2=pi*(double(A.spotD)/2)^2;
Sknown=(1-double(A.R))*double(S.E)*double(A.PRR)/spotArea_cm2 ...
    *double(A.alpha).*exp(-double(A.alpha)*100*z) ...
    /(double(A.rho0)*double(A.Cp));
Sknown(end)=0;
heatBasis_Ks=double(S.heatBasis_Ks(:));
closureBasis_K=double(S.closureBasis_K);

% Hold out EVERY 5th saved time frame from ALL observation-based losses.
heldOutTimes=5:5:nT;
trainTimes=setdiff(2:nT,heldOutTimes);
% Both frame j and j+1 must be training frames for teacher-forced CN.
validSteps=setdiff(1:nT-1,unique([heldOutTimes,heldOutTimes-1]));
assert(numel(validSteps)>20,'Not enough non-held-out CN steps.');
nearZ=min(nZ-1,35);

aH=dlarray(double(S.aH_est));
aT=dlarray(double(S.aT_est));
maxIters=1600;nData=320;nPhys=160;nTeacher=240;nBC=48;
netLR=4e-4;coeffLR=1.2e-3;
avgN=[];avgSqN=[];avgH=[];avgSqH=[];avgT=[];avgSqT=[];
lossHist=zeros(maxIters,1);aHhist=zeros(maxIters,1);aThist=zeros(maxIters,1);
mu=D*dt/(2*dz^2);

fprintf('\n===== STEP 21: REFINED COUPLED PINN - SYNTHETIC =====\n');
fprintf('Warm-started from Step19: aH=%.5f, aT=%.5f\n',double(S.aH_est),double(S.aT_est));
fprintf('Observed CN constraints use training frames ONLY (not held-out frames).\n');
fprintf('Training %d additional iterations...\n',maxIters);
tic;
for iter=1:maxIters
    % Temperature observations (never sample held-out time frames).
    iD=randi(nZ,1,nData);
    iD(1:round(0.7*nData))=randi(nearZ,1,round(0.7*nData));
    jD=trainTimes(randi(numel(trainTimes),1,nData));
    XD=dlarray([reshape(x(iD),1,[]);reshape(tau(jD),1,[])],'CB');
    UD=dlarray(reshape(U(sub2ind([nZ nT],iD,jD)),1,[]),'CB');

    % CN collocation on network-predicted temperature values.
    iP=randi([2 nZ-1],1,nPhys);
    iP(1:round(0.7*nPhys))=randi([2 nearZ],1,round(0.7*nPhys));
    jP=validSteps(randi(numel(validSteps),1,nPhys));
    XP=makeSixPoints(x,tau,iP,jP);
    srcP=dlarray(reshape(dt*Sknown(iP),1,[]),'CB');
    hP=dlarray(reshape(dt*heatBasis_Ks(iP),1,[]),'CB');
    indP=sub2ind([nZ,nT-1],iP,jP);
    qP=dlarray(reshape(closureBasis_K(indP),1,[]),'CB');

    % Teacher-forced CN constraints ONLY from known training snapshots.
    iQ=randi([2 nZ-1],1,nTeacher);
    iQ(1:round(0.7*nTeacher))=randi([2 nearZ],1,round(0.7*nTeacher));
    jQ=validSteps(randi(numel(validSteps),1,nTeacher));
    idOld=sub2ind([nZ,nT],iQ,jQ);
    idNew=sub2ind([nZ,nT],iQ,jQ+1);
    lapOld=Tref(sub2ind([nZ,nT],iQ-1,jQ))-2*Tref(idOld)+ ...
           Tref(sub2ind([nZ,nT],iQ+1,jQ));
    lapNew=Tref(sub2ind([nZ,nT],iQ-1,jQ+1))-2*Tref(idNew)+ ...
           Tref(sub2ind([nZ,nT],iQ+1,jQ+1));
    % IMPORTANT MATLAB dimension fix: indexed matrix temperatures can be
    % ROW vectors while indexing column Sknown returns a COLUMN vector.
    % Subtracting row - column broadcasts to nTeacher-by-nTeacher, which
    % previously crashed the teacher loss. Force ALL sampled terms to 1xN.
    deltaCN=reshape(Tref(idNew)-Tref(idOld)-mu*(lapOld+lapNew),1,[]);
    sourceIncrement=reshape(dt*Sknown(iQ),1,[]);
    teacherH=reshape(dt*heatBasis_Ks(iQ),1,[]);
    idQ=sub2ind([nZ,nT-1],iQ,jQ);
    teacherQ=reshape(closureBasis_K(idQ),1,[]);
    assert(isequal(size(deltaCN),[1 nTeacher]) && ...
           isequal(size(sourceIncrement),[1 nTeacher]) && ...
           isequal(size(teacherH),[1 nTeacher]) && ...
           isequal(size(teacherQ),[1 nTeacher]), ...
           'Teacher-forced CN samples must all be 1-by-nTeacher.');
    obsCN=dlarray(deltaCN-sourceIncrement,'CB');
    hQ=dlarray(teacherH,'CB');
    qQ=dlarray(teacherQ,'CB');

    xi=linspace(0,1,nBC);tb=linspace(0,1,nBC);
    Xinit=dlarray([xi;zeros(1,nBC)],'CB');
    Xbottom=dlarray([ones(1,nBC);tb],'CB');

    [loss,gNet,gH,gT]=dlfeval(@refinedCoupledLoss,net,aH,aT, ...
        XD,UD,XP,srcP,hP,qP,obsCN,hQ,qQ, ...
        Xinit,Xbottom,nPhys,mu,Tscale);

    % Small late-stage learning-rate reductions prevent drifting.
    if iter<=800
        multiplier=1;
    elseif iter<=1300
        multiplier=0.5;
    else
        multiplier=0.25;
    end
    [net,avgN,avgSqN]=adamupdate(net,gNet,avgN,avgSqN,iter,netLR*multiplier);
    [aH,avgH,avgSqH]=adamupdate(aH,gH,avgH,avgSqH,iter,coeffLR*multiplier);
    [aT,avgT,avgSqT]=adamupdate(aT,gT,avgT,avgSqT,iter,coeffLR*multiplier);
    lossHist(iter)=double(extractdata(loss));
    aHhist(iter)=double(extractdata(aH));
    aThist(iter)=double(extractdata(aT));
    assert(isfinite(lossHist(iter)),'Training diverged at iteration %d',iter);
    if iter==1||mod(iter,400)==0
        fprintf('Iter %4d | loss %.5g | aH %.5f | aT %.5f\n', ...
            iter,lossHist(iter),aHhist(iter),aThist(iter));
    end
end
runtime_s=toc;
aH_est=aHhist(end);aT_est=aThist(end);

% Held-out temperature fit: no temperature observations from these frames.
[xH,tH]=ndgrid(x,tau(heldOutTimes));
XH=dlarray([xH(:)';tH(:)'],'CB');
UH=double(extractdata(forward(net,XH)));
heldOutU=U(:,heldOutTimes);
heldOutRMSE_K=sqrt(mean((Tscale*UH(:)-Tscale*heldOutU(:)).^2));

errH=100*abs(aH_est-double(S.aH_true))/abs(double(S.aH_true));
errT=100*abs(aT_est-double(S.aT_true))/abs(double(S.aT_true));
fprintf('\n===== STEP 21: REFINED COUPLED PINN RESULTS =====\n');
fprintf('                                   Step19         Step21\n');
fprintf('Heat-source amplitude aH           %8.5f       %8.5f\n',double(S.aH_est),aH_est);
fprintf('Temperature closure amplitude aT   %8.5f       %8.5f\n',double(S.aT_est),aT_est);
fprintf('Heat-source relative error (%%)      %8.2f       %8.2f\n', ...
    100*abs(double(S.aH_est)-double(S.aH_true))/abs(double(S.aH_true)),errH);
fprintf('Closure relative error (%%)          %8.2f       %8.2f\n', ...
    100*abs(double(S.aT_est)-double(S.aT_true))/abs(double(S.aT_true)),errT);
fprintf('Held-out temperature RMSE (K)      %8.3f       %8.3f\n', ...
    double(S.heldOutRMSE_K),heldOutRMSE_K);
fprintf('Additional training time: %.1f seconds\n',runtime_s);
fprintf('This is SYNTHETIC, observation-assisted validation, not PDMS identification.\n');

figure('Name','Step 21: synthetic coefficient comparison');
bar([double(S.aH_true),double(S.aT_true); ...
    double(S.aH_est),double(S.aT_est);aH_est,aT_est]);
set(gca,'XTickLabel',{'Planted truth','Step19','Step21'});
ylabel('Dimensionless amplitude');
legend('Heat-source aH','Temperature closure aT','Location','best');
title('Observation-assisted coupled PINN validation (synthetic only)');grid on;
saveas(gcf,'step21_coefficients.png');

figure('Name','Step 21: continued training loss');
semilogy(lossHist,'LineWidth',1.4);grid on;
xlabel('Additional iteration');ylabel('Weighted training loss');
title('Refined coupled training with observed-temperature CN constraint');
saveas(gcf,'step21_continued_training_loss.png');

jPlot=heldOutTimes(round(numel(heldOutTimes)*0.65));
XPLOT=dlarray([x';repmat(tau(jPlot),1,nZ)],'CB');
Up=double(extractdata(forward(net,XPLOT)));
figure('Name','Step 21: held-out synthetic temperature');
plot(z*1e6,T0+Tscale*Up(:),'LineWidth',1.6);hold on;
plot(z*1e6,Tref(:,jPlot),'k--','LineWidth',1.6);hold off;
xlabel('Depth (micrometers)');ylabel('Temperature (K)');
title(sprintf('Held-out synthetic field at %.2f microseconds',times(jPlot)*1e6));
legend('Refined coupled PINN','Synthetic CN reference','Location','best');grid on;
saveas(gcf,'step21_temperature_comparison.png');

save('step21_refined_coupled_PINN.mat','net','aH_est','aT_est','errH','errT', ...
     'heldOutRMSE_K','runtime_s','lossHist','aHhist','aThist');
fprintf('Saved step21_refined_coupled_PINN.mat and three PNG figures.\n');

function XP=makeSixPoints(x,tau,i,j)
   xc=reshape(x(i),1,[]);
   xm=reshape(x(i-1),1,[]);xp=reshape(x(i+1),1,[]);
   t0=reshape(tau(j),1,[]);t1=reshape(tau(j+1),1,[]);
   XP=dlarray([[xc;t0],[xm;t0],[xp;t0],[xc;t1],[xm;t1],[xp;t1]],'CB');
end

function [loss,gNet,gH,gT]=refinedCoupledLoss(net,aH,aT, ...
             XD,UD,XP,src,h,q,obsCN,hQ,qQ,Xinit,Xbottom,nP,mu,Tscale)
    Udata=forward(net,XD);
    Ldata=mean((Udata-UD).^2,'all');
    V=forward(net,XP);
    c0=V(1:nP);l0=V(nP+1:2*nP);r0=V(2*nP+1:3*nP);
    c1=V(3*nP+1:4*nP);l1=V(4*nP+1:5*nP);r1=V(5*nP+1:6*nP);
    lap0=l0-2*c0+r0;lap1=l1-2*c1+r1;
    % Discrete CN residual in K per step on NETWORK temperature field:
    % src is the known-source increment dt*Sknown in K per step.
    pdeK=Tscale*(c1-c0-mu*(lap0+lap1)) -src-aH*h-aT*q;
    Lphysics=mean((pdeK/Tscale).^2,'all');
    % Elementwise teacher residual: all tensors must be 1-by-nTeacher.
    Lteacher=mean((obsCN-aH*hQ-aT*qQ).^2,'all');
    Lbc=mean(forward(net,Xinit).^2,'all')+ ...
        mean(forward(net,Xbottom).^2,'all');
    loss=20*Ldata + 10*Lphysics + 5*Lteacher + 2*Lbc;
    [gNet,gH,gT]=dlgradient(loss,net.Learnables,aH,aT);
end