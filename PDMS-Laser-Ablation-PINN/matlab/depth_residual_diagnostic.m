%% Assignment #1: Nine-case experimental residual diagnostic
% NEXT STEP AFTER known-D PINN validation and learning-rate experiment.
%
% PURPOSE
%   (1) Read the nine professor-REPORTED FDTD and experimental crater depths.
%   (2) Fit a deliberately simple, smooth empirical discrepancy model,
%       using laser fluence and overlap as predictors.
%   (3) Evaluate both in-sample fit and leave-one-out predictions to detect
%       overfitting when only nine measured depths are available.
%   (4) Save a benchmark for a later *physical* PDE/PINN correction.
%
% IMPORTANT SCIENTIFIC LIMITATION
%   This is an EMPIRICAL DEPTH CORRECTION, not the professor's requested
%   Res_heat_source(z,t) or Res_temperature(z,t) PINN. It does NOT modify
%   the heat equation or re-run the FDTD simulation. These nine baseline
%   FDTD depths are supplied by the professor and are NOT outputs from
%   our short, three-energy, 10-microsecond MATLAB simulation.
%   Do not call the fitted depths "corrected FDTD" in your report.
%
% REQUIREMENTS
%   MATLAB base installation; table.mat from prepare_experiment_data.m.
%   This preparatory model does not require Deep Learning Toolbox.

clear; clc; close all;
assert(isfile('table.mat'), ...
    'table.mat missing. Run prepare_experiment_data.m first.');
S = load('table.mat');
required = {'overlap_pct','fluence_J_cm2','z_ablationFDTD_um', ...
            'z_ablationExp_um','deltaZ_um'};
for k = 1:numel(required)
    assert(isfield(S,required{k}), ...
        'Missing variable %s in table.mat.', required{k});
end

O = double(S.overlap_pct(:));
F = double(S.fluence_J_cm2(:));
zFDTD = double(S.z_ablationFDTD_um(:));
zExp = double(S.z_ablationExp_um(:));
deltaMeasured = double(S.deltaZ_um(:));
nCases = numel(deltaMeasured);
assert(nCases == 9 && all([numel(O),numel(F),numel(zFDTD), ...
    numel(zExp)] == nCases),'Expected the nine-case professor table.');
assert(all(isfinite([O;F;zFDTD;zExp;deltaMeasured])), ...
    'Inputs contain NaN or Inf.');
assert(max(abs(zFDTD-zExp-deltaMeasured)) < 1e-9, ...
    'Reported mismatches do not match FDTD minus experiment.');

%% Physically interpretable predictors: normalizations fixed by input units
% Center is a reference setting, scaling puts each variable around [-1,1].
fNorm = (F - 1154) / (1652 - 792);
oNorm = (O - 90) / 5;
% Linear interaction allows fluence's effect to vary with overlap, without
% using nine independent trainable values for the nine measurements.
X = [ones(nCases,1), fNorm, oNorm, fNorm.*oNorm];
featureNames = {'intercept','fluence effect','overlap effect','interaction'};

%% Ridge-regularized discrepancy model
% We do not penalize the intercept (average depth error), but we penalize
% slopes to avoid exaggerated extrapolations from nine observations.
lambda = 0.5;                           % provisional regularization strength
P = diag([0 1 1 1]);                    % intercept unpenalized
coeff = (X'*X + lambda*P) \ (X'*deltaMeasured);
correctionTrain = max(0, X*coeff);      % no negative correction for this case
zEmpiricalFit = zFDTD - correctionTrain;

%% Leave-one-out cross validation (LOOCV)
% For each condition, train on the other EIGHT rows and predict the held-out
% mismatch. These predictions are an out-of-sample diagnostic on the small
% supplied table; they are not independent experimental replication.
correctionLOO = zeros(nCases,1);
for i = 1:nCases
    train = true(nCases,1); train(i) = false;
    Xi = X(train,:); yi = deltaMeasured(train);
    coeffLOO = (Xi'*Xi + lambda*P) \ (Xi'*yi);
    correctionLOO(i) = max(0, X(i,:)*coeffLOO);
end
zEmpiricalLOO = zFDTD - correctionLOO;

%% Quantify the original baseline and two estimates
errBaseline = zFDTD-zExp;
errFit = zEmpiricalFit-zExp;
errLOO = zEmpiricalLOO-zExp;
MAE_before_um = mean(abs(errBaseline));
RMSE_before_um = sqrt(mean(errBaseline.^2));
MAE_fit_um = mean(abs(errFit));
RMSE_fit_um = sqrt(mean(errFit.^2));
MAE_LOO_um = mean(abs(errLOO));
RMSE_LOO_um = sqrt(mean(errLOO.^2));

fprintf('\n===== NINE-CASE RESIDUAL DIAGNOSTIC =====\n');
fprintf('                          MAE (um)     RMSE (um)\n');
fprintf('Original reported FDTD   %8.3f      %8.3f\n', ...
    MAE_before_um,RMSE_before_um);
fprintf('Empirical fitted depths  %8.3f      %8.3f\n', ...
    MAE_fit_um,RMSE_fit_um);
fprintf('Empirical LOO depths     %8.3f      %8.3f\n', ...
    MAE_LOO_um,RMSE_LOO_um);
fprintf('Regularization lambda = %.2f\n',lambda);
fprintf('\nEmpirical mismatch coefficients (units: um):\n');
for j = 1:numel(coeff)
    fprintf('%-18s %+9.5f\n',featureNames{j},coeff(j));
end
fprintf(['\nIMPORTANT: These are depth-level statistical estimates, NOT a PINN\n' ...
    'identification of heat-source / temperature residual fields, and\n' ...
    'NOT a re-simulation of the nine laser conditions.\n']);

%% Table for analysis: keep in-sample and held-out predictions separate
comparison = table((1:nCases)',O,F,zFDTD,zExp,deltaMeasured, ...
    correctionTrain,zEmpiricalFit,correctionLOO,zEmpiricalLOO, ...
    'VariableNames',{'Case','Overlap_pct','Fluence_Jcm2', ...
    'ReportedFDTD_um','Experiment_um','MeasuredMismatch_um', ...
    'FittedCorrection_um','EmpiricalFitDepth_um', ...
    'LOOCVCorrection_um','EmpiricalLOODepth_um'});
disp(comparison);

%% Figure 1: original reported data and two empirical fits
figure('Name','Nine-case depth mismatch: diagnostic only');
plot(1:nCases,zFDTD,'o-','LineWidth',1.5); hold on;
plot(1:nCases,zExp,'ks-','LineWidth',1.5);
plot(1:nCases,zEmpiricalFit,'d--','LineWidth',1.5);
plot(1:nCases,zEmpiricalLOO,'x:','LineWidth',1.5); hold off;
grid on; xticks(1:nCases);
xlabel('Professor-reported laser test condition (1 to 9)');
ylabel('Ablation depth (micrometers)');
title('Empirical residual fit: diagnostic, NOT corrected FDTD');
legend('Original FDTD (professor)','Experiment (professor)', ...
    'Empirical fit (same nine cases)','Leave-one-out prediction', ...
    'Location','northwest');
saveas(gcf,'depth_residual_diagnostic.png');

%% Figure 2: the residuals themselves (including LOOCV errors)
figure('Name','Mismatch prediction performance');
plot(1:nCases,deltaMeasured,'ko-','LineWidth',1.5); hold on;
plot(1:nCases,correctionTrain,'d--','LineWidth',1.5);
plot(1:nCases,correctionLOO,'x:','LineWidth',1.5); hold off;
grid on; xticks(1:nCases);
xlabel('Professor-reported laser test condition (1 to 9)');
ylabel('FDTD minus experiment (micrometers)');
title('Depth mismatch surface: empirical fit vs leave-one-out');
legend('Measured mismatch','Fitted mismatch','Leave-one-out mismatch', ...
    'Location','northwest');
saveas(gcf,'depth_residual_LOOCV.png');

%% Save as a *diagnostic* result, not physical/PINN corrections
save('depth_residual_diagnostic.mat', ...
    'comparison','coeff','lambda','featureNames', ...
    'MAE_before_um','RMSE_before_um', ...
    'MAE_fit_um','RMSE_fit_um','MAE_LOO_um','RMSE_LOO_um');
writetable(comparison,'depth_residual_diagnostic.csv');
fprintf('\nSaved depth_residual_diagnostic.mat, .csv and two .png figures.\n');
fprintf(['NEXT PHYSICS STEP: implement and verify an overlap-/pulse-aware\n' ...
    'FDTD capable of generating all nine conditions, then learn bounded\n' ...
    'Res_heat_source(z,t) and/or Res_temperature(z,t) using a PDE loss\n' ...
    'plus an end-to-end crater-depth loss.\n']);