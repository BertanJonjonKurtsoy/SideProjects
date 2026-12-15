%% Ti-6Al-4V laser polishing: run THIS file first.
% Base MATLAB only for verification and thermal FEM.
% Run sections separately. Do not start a sweep before inspecting one case.
clear; clc;
addpath(fileparts(mfilename('fullpath')));
checks = run_project('verify');
assert(all(checks.passed),'Resolve verification failures before the diagnostic.');
r = run_project('diagnostic');
% Next, from the Command Window:
% r = run_project('baseline');                  % Three passes, actual pulse train
% table = run_project('refine');                % More expensive; diagnostic by default
% table = run_project('compare_pulses');        % Does not auto-enable averaging
%
% c=project_config('baseline');
% c.pinn.iterations=100; c.pinn.seeds=11;         % Smoke run first
% run_project('pinn',c,'FULL_PATH_TO_thermal_case.mat');
% Then 5000 iterations x 3 seeds, after the 100-iteration smoke run works.
