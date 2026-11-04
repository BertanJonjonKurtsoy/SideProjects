%% TASK B1 - Connect the four thermal residuals to nine experimental depths
% A FORWARD-MODEL / IDENTIFIABILITY TEST, not an experimental PINN fit.
%
% WHAT IS FROM THE ASSIGNMENT PDF:
%   - 1-D heat equation, Beer-Lambert absorption, Crank-Nicolson scheme
%   - 2400 K threshold, 5 ns pulse, 10 Hz repetition, laser energies
%   - nine reported FDTD / experimental depth pairs
%
% ADDITIONAL ASSUMPTIONS (NOT MEASURED OR SUPPLIED):
%   A1: One isolated 5-ns pulse per laser condition, 200 ns cooldown.
%   A2: Excess energy above 2400 K is accumulated as an enthalpy sink on
%       a FIXED grid; no material cells are actually removed.
%   A3: The illustrative sink-energy/volume is H_eff = 4.0e6 J/cm^3.
%   A4: N_proxy = 1/(1-overlap), a GEOMETRIC exposure proxy (NOT number of
%       pulses during the simulation); summed equivalent thickness = N_proxy
%       times one-pulse equivalent thickness. Scan timing is unknown.
%   A5: Four predefined depth/time basis shapes for two heat-source and
%       two temperature-closure residual coefficients. They are not unique.
%
% PURPOSE: Test whether this declared forward mapping lets FOUR coefficients
% be identified from the NINE terminal depths. Do not fit if it does not.
% INPUT: table.mat from prepare_experiment_data.m
% TOOLBOX: base MATLAB sparse matrices (no Deep Learning Toolbox needed).
% OUTPUT: taskB1_forward_identifiability.mat/.csv and two PNG figures.

clear; clc; close all;
assert(isfile('table.mat'), ...
    'Run prepare_experiment_data.m to create table.mat first.');
D = load('table.mat');
required = {'overlap_pct','fluence_J_cm2','z_ablationFDTD_um','z_ablationExp_um'};
for k = 1:numel(required)
    assert(isfield(D,required{k}), 'table.mat missing %s',required{k});
end
overlap = double(D.overlap_pct(:));
fluence = double(D.fluence_J_cm2(:));
zReported = double(D.z_ablationFDTD_um(:));
zExp = double(D.z_ablationExp_um(:));
assert(numel(overlap)==9 && numel(fluence)==9 && numel(zExp)==9, ...
    'Expected nine depth conditions.');

%% Physical constants (cm, s, J, K, g): original assignment values
P.T0 = 300;
P.Tv = 2400;
P.R = 0.5;
P.alpha = 5.0e4;              % cm^-1, optical length 0.2 um
P.rho = 0.967;                 % g/cm^3
P.Cp = 0.611;                 % J/(g K)
P.k = 0.25;                   % W/(cm K), assumption about source units
P.D = P.k/(P.rho*P.Cp);       % cm^2/s
P.pulse = 5e-9;               % s
P.dt = 0.5e-9;                % s, 10 steps during pulse
P.tEnd = 200e-9;              % s, AFTER a single pulse
P.L = 100e-4;                 % cm = 100 um
P.dz = 0.1e-4;                % cm = 0.1 um (fine grid)
P.H_eff = 4e6;                % J/cm^3, ILLUSTRATIVE, NOT measured
P.z = (0:P.dz:P.L)';
P.nZ = numel(P.z);
P.nSteps = round(P.tEnd/P.dt);
P.nPulse = round(P.pulse/P.dt);
assert(P.nPulse==10 && P.nSteps==400,'Pulse time discretization mismatch.');

% Finite volume cell widths including half-cells at both endpoints.
lo = max(0,P.z-P.dz/2);
hi = min(P.L,P.z+P.dz/2);
P.cellWidth = hi-lo;
P.absorber = (exp(-P.alpha*lo)-exp(-P.alpha*hi))./P.cellWidth;
P.absorber(end)=0; % bottom fixed-temperature node is not heated

% Crank-Nicolson: insulating surface, fixed 300 K at the lower boundary.
n = P.nZ; e = ones(n,1);
Lap = spdiags([e -2*e e],[-1 0 1],n,n);
Lap(1,2)=2; Lap(end,:)=0;
mu = P.D*P.dt/(2*P.dz^2);
P.A = speye(n)-mu*Lap;
P.B = speye(n)+mu*Lap;
P.A(end,:)=0; P.A(end,end)=1;
P.B(end,:)=0;
P.solveA = decomposition(P.A,'lu');

%% Stage 1: baseline with ALL FOUR amplitudes set to zero.
% The four amplitudes are not the synthetic Task A values. Those were
% PLANTED parameters and MUST NOT be reused as measured PDMS properties.
a0 = zeros(4,1);
uniqueF = unique(fluence);
nF = numel(uniqueF);
assert(nF==3,'Expected the three fluences from the assignment table.');

pulseSink0 = zeros(nF,1);
for f = 1:nF
    pulseSink0(f) = pulseSinkForward(uniqueF(f),a0,P);
end
Nproxy = 1./(1-overlap/100);
sinkForCase_Jcm2 = zeros(9,1);
for c=1:9
    f = find(uniqueF==fluence(c),1);
    sinkForCase_Jcm2(c) = Nproxy(c)*pulseSink0(f);
end
% This is an ENERGY-EQUIVALENT THICKNESS, NOT a moving-boundary crater depth.
depthProxy_um = 1e4*sinkForCase_Jcm2/P.H_eff;
MAE_proxy = mean(abs(depthProxy_um-zExp));
RMSE_proxy = sqrt(mean((depthProxy_um-zExp).^2));
MAE_reported = mean(abs(zReported-zExp));

%% Stage 2: finite-difference sensitivity of depth to four residual amps
% Central perturbations are FORWARD evaluations, not training iterations.
perturb = 0.05;
sens = zeros(9,4);  % units um of equivalent depth / unit amplitude
for k=1:4
    aplus=a0; aplus(k)=perturb;
    aminus=a0; aminus(k)=-perturb;
    onePlus=zeros(nF,1); oneMinus=zeros(nF,1);
    for f=1:nF
        onePlus(f)=pulseSinkForward(uniqueF(f),aplus,P);
        oneMinus(f)=pulseSinkForward(uniqueF(f),aminus,P);
    end
    for c=1:9
        f=find(uniqueF==fluence(c),1);
        sens(c,k)=1e4*Nproxy(c)*(onePlus(f)-oneMinus(f)) ...
                       /(2*perturb*P.H_eff);
    end
end

% Normalize columns to compare their shapes independent of magnitudes.
colNorm = sqrt(sum(sens.^2,1));
Snormalized = sens./max(colNorm,eps);
singularValues = svd(Snormalized,'econ');
if isempty(singularValues)
    effectiveRank = 0;
else
    effectiveRank = sum(singularValues>1e-3*singularValues(1));
end
numericRank = rank(sens);
% Structural fact: under A4, nine cases = three independently modeled
% fluences multiplied by three overlap factors; hence rank <= 3.
assert(numericRank<=3, 'The exposure-proxy assumption should limit rank <=3.');

%% Report and save
resultTable=table(overlap,fluence,zReported,zExp,Nproxy,depthProxy_um, ...
    depthProxy_um-zExp, 'VariableNames', ...
    {'Overlap_pct','Fluence_Jcm2','ReportedFDTD_um','Experiment_um', ...
     'GeometricExposureProxy','EquivalentDepthProxy_um', ...
     'EquivalentMinusExperiment_um'});
writetable(resultTable,'taskB1_forward_mapping.csv');

fprintf('\n===== TASK B1: EXPERIMENTAL FORWARD-MAP FEASIBILITY =====\n');
fprintf('Actual experimental conditions: %d\n',numel(zExp));
fprintf('Declared H_eff: %.3g J/cm^3 (ASSUMED)\n',P.H_eff);
fprintf('One pulse: %.1f ns; cooling: %.0f ns; overlap via GEOMETRIC proxy\n', ...
        P.pulse*1e9,P.tEnd*1e9);
fprintf('Original reported FDTD depth MAE: %.3f um\n',MAE_reported);
fprintf('Assumed energy-equivalent depth MAE: %.3f um; RMSE: %.3f um\n', ...
        MAE_proxy,RMSE_proxy);
fprintf('Depth sensitivity matrix: %d conditions x %d coefficients\n', ...
        size(sens,1),size(sens,2));
fprintf('Numerical rank: %d/4; effective rank (1e-3 threshold): %d/4\n', ...
        numericRank,effectiveRank);
fprintf('Normalized sensitivity singular values: %s\n', ...
        mat2str(singularValues',4));
if numericRank<4 || effectiveRank<4
    fprintf(['NOT IDENTIFIABLE: Four residual amplitudes cannot be uniquely\n' ...
       'estimated under this geometric-overlap + enthalpy-budget mapping.\n']);
else
    fprintf('Locally full-rank only; verify robustness before any fit.\n');
end
fprintf(['This is NOT an experimentally trained PINN. No PINN coefficients\n' ...
  'have been updated, no moving surface or true pulse train modeled.\n']);
fprintf('Real missing inputs: scan timing / pulse footprints, ablation law,\n');
fprintf('and preferably spatial/temporal temperature observations.\n');
disp(resultTable);

figure('Name','Task B1: depth forward-map feasibility');
plot(1:9,zExp,'ko-','LineWidth',1.5);hold on;
plot(1:9,zReported,'s--','LineWidth',1.2);
plot(1:9,depthProxy_um,'d-','LineWidth',1.3);hold off;
xlabel('Experimental condition');ylabel('Depth / energy-equivalent thickness (um)');
title('Depth observations vs assumed forward mapping (NOT calibrated)');
legend('Experiment','Reported FDTD','Energy-equivalent proxy','Location','northwest');
grid on; xticks(1:9);
saveas(gcf,'taskB1_forward_depth_comparison.png');

figure('Name','Task B1: four coefficient sensitivity');
imagesc(Snormalized);colorbar;
xticks(1:4);xticklabels({'aH1','aH2','aT1','aT2'});
yticks(1:9);xlabel('Four coupled residual amplitudes');
ylabel('Experimental condition');title('Column-normalized depth sensitivity');
saveas(gcf,'taskB1_four_coefficient_sensitivity.png');

Pmeta = rmfield(P,{'A','B','solveA'}); % omit solver object from MAT file
save('taskB1_forward_identifiability.mat','resultTable','sens', ...
    'Snormalized','singularValues','numericRank','effectiveRank', ...
    'MAE_proxy','RMSE_proxy','MAE_reported','Pmeta','a0','pulseSink0','uniqueF');
fprintf('Saved taskB1_forward_identifiability.mat, CSV, and two PNG figures.\n');

%% Local function: one absorbed pulse -> heat-equation update -> energy sink.
function sink_Jcm2 = pulseSinkForward(fluence_Jcm2,a,P)
    % base source: Beer-Lambert converted from absorbed energy to K/s
    src = (1-P.R)*fluence_Jcm2/P.pulse*P.absorber/(P.rho*P.Cp);
    src(end)=0;
    % Two heat source bases and two temperature closure bases. Their
    % shapes are illustrative. All amplitudes are dimensionless.
    z=P.z; absorbLength=1/P.alpha;
    H1 = 0.25*src.*exp(-z/(5e-4));
    H2 = 0.25*src.*(z/absorbLength).*exp(-z/(3*absorbLength));
    Q1 = 0.25*P.dt*src;
    Q2 = 0.25*P.dt*src.*(z/absorbLength).*exp(-z/(3*absorbLength));
    H1(end)=0;H2(end)=0;Q1(end)=0;Q2(end)=0;

    T=P.T0*ones(P.nZ,1);
    sink_Jcm2=0;
    for j=1:P.nSteps
        addK=zeros(P.nZ,1);
        if j<=P.nPulse
            phase = (j-0.5)/P.nPulse;
            % integrated source and temperature-closure corrections
            addK=P.dt*(src + a(1)*H1 + a(2)*H2) ...
                  + a(3)*Q1*(sin(pi*phase)^2) ...
                  + a(4)*Q2*(cos(pi*phase/2)^2);
        end
        rhs=P.B*T+addK;
        rhs(end)=P.T0;
        trial=P.solveA\rhs;
        % Enthalpy cap: removed energy is accumulated but NO cells move.
        sink_Jcm2=sink_Jcm2 + P.rho*P.Cp*sum( ...
            max(trial-P.Tv,0).*P.cellWidth);
        T=min(trial,P.Tv);
        T(end)=P.T0;
    end
end