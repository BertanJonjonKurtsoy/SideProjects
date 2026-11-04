%% Assignment 1: Save baseline FDTD temperature data for PINN validation
% Adapted from the professor's PDF, pages 3-7.
% FIXES: executable script, consistent grid/boundaries, fast implicit solve,
%        and storing only sampled surface temperatures (not an 8M-column array).
% IMPORTANT: This is a baseline CODE CHECK, not a reproduction of all 9
% overlapping laser conditions, and not the PINN-corrected model.

clear; clc; close all;

%% 1) Constants in the professor's units: cm, s, K, J
Tv    = 2400;                 % K; ablation/decomposition threshold
L     = 100e-4;              % cm; thickness = 100 micrometers
dz    = 1e-4;                % cm; spatial grid step = 1 micrometer
dt    = 500e-12;             % s; time step = 0.5 nanosecond
tEnd  = 10e-6;              % s; short initial test (NOT the PDF's 4000 us)
E     = [0.035 0.051 0.073];% J; three pulse energies
T0    = 300;                 % K; initial and bottom temperature
k     = 0.25;                % J/(s cm K); as supplied in PDF
Cp    = 0.611;               % J/(g K); as supplied in PDF
rho0  = 0.967;               % g/cm^3; reference density
alpha = 5e4;                 % 1/cm; Beer-Lambert absorption coefficient
R     = 0.5;                 % laser reflectivity
PRR   = 10;                  % 1/s; pulse repetition rate
spotD = 0.75e-2;             % cm; spot diameter (75 micrometers)

% As in the professor's code, thermal diffusivity is held at reference value.
Dthermal = k/(rho0*Cp);      % cm^2/s
z = (0:dz:L)';               % cm; z=0 is the surface
n = numel(z);
nSteps = round(tEnd/dt);

%% 2) Implicit Crank-Nicolson matrices for 1-D diffusion
% Top: zero-flux (insulated) surface. Bottom: T = T0.
e = ones(n,1);
Lap = spdiags([e -2*e e],[-1 0 1],n,n);
Lap(1,2) = 2;               % Neumann (zero-gradient) at surface
Lap(n,:) = 0;               % Dirichlet at bottom, enforced below
mu = Dthermal*dt/(2*dz^2);
A = speye(n) - mu*Lap;
B = speye(n) + mu*Lap;
A(n,:) = 0;
A(n,n) = 1;
B(n,:) = 0;
solverA = decomposition(A,'lu');

%% 3) Run three energies, saving a small set of output samples
recordEvery = 100;           % save once every 100 time steps
recordAt = 0:recordEvery:nSteps;
timeSamples = recordAt*dt;   % seconds
Tsurface = zeros(numel(recordAt),numel(E));
% Temperature snapshots: rows = depth locations, columns = saved times,
% pages = three laser energies. Initial condition included as sample 1.
T_snapshots_K = zeros(n,numel(recordAt),numel(E));
Tfinal = zeros(n,numel(E));
predictedDepth_um = zeros(1,numel(E));

for c = 1:numel(E)
    T = T0*ones(n,1);
    TmaxAtDepth = T;
    Tsurface(1,c) = T(1);
    T_snapshots_K(:,1,c) = T;
    sampleNum = 1;

    area = pi*(spotD/2)^2;   % cm^2
    Ia = E(c)*PRR/area;     % W/cm^2, professor's AVERAGE intensity
    absorbedSource = (1-R)*Ia*alpha*exp(-alpha*z); % J/(s cm^3)

    for j = 1:nSteps
        % Temperature-dependent density used for heat-source scaling,
        % matching the piecewise relation in the professor's code.
        rho = 0.800*ones(n,1);
        cold = T < 500;
        theta = T(cold)-273;
        rho(cold) = 0.9919 - 8.925e-4*theta + ...
                    2.65e-7*theta.^2 - 3e-11*theta.^3;

        sourceKperS = absorbedSource./(rho*Cp);
        sourceKperS(end) = 0;  % bottom held at 300 K
        rhs = B*T + dt*sourceKperS;
        rhs(end) = T0;
        T = solverA\rhs;
        TmaxAtDepth = max(TmaxAtDepth,T);

        if mod(j,recordEvery) == 0
            sampleNum = sampleNum+1;
            Tsurface(sampleNum,c) = T(1);
            T_snapshots_K(:,sampleNum,c) = T;
        end
    end

    Tfinal(:,c) = T;
    ablatedNodes = find(TmaxAtDepth >= Tv);
    if ~isempty(ablatedNodes)
        predictedDepth_um(c) = z(ablatedNodes(end))*1e4;
    end
    fprintf('Energy %.0f mJ: maximum T = %.2f K, threshold depth = %.1f um\n', ...
            E(c)*1000, max(TmaxAtDepth), predictedDepth_um(c));
end

%% 4) Two baseline plots
labels = {'35 mJ','51 mJ','73 mJ'};
figure(1); clf;
plot(timeSamples*1e6,Tsurface,'LineWidth',1.5);
yline(Tv,'k--','T_v = 2400 K');
xlabel('Time (microseconds)'); ylabel('Surface temperature (K)');
title('PDMS surface temperature: baseline Crank-Nicolson model');
legend(labels,'Location','best'); grid on;

figure(2); clf;
plot(z*1e4,Tfinal,'LineWidth',1.5);
yline(Tv,'k--','T_v = 2400 K');
xlabel('Depth (micrometers)'); ylabel('Temperature (K)');
title(sprintf('PDMS temperature vs depth at t = %.1f microseconds',tEnd*1e6));
legend(labels,'Location','best'); grid on;

% NOTE: If the 2400 K threshold is not reached, the calculated depth is 0.
% This is an honest result for the chosen short test, NOT proof of a bug.
% This code preserves the PDF's *average-intensity* source and does not
% include multiple overlapping pulses; it cannot alone reproduce the
% experimental nine-case ablation depths shown on page 8.

%% 5) Export actual FDTD-generated temperature profiles for PINN training
% Separate from table.mat (the professor-reported nine-case depth table).
% NOTE: These snapshots are from our 10-microsecond three-energy test,
% without any overlap/pulse accumulation model.
z_m = z*1e-2;          % convert spatial grid from centimeters to meters
timeSamples_s = timeSamples(:)'; % seconds, 1 x saved time samples
energies_J = E(:)';   % Joules
Dtrue_m2s = Dthermal*1e-4; % cm^2/s -> m^2/s
source_model = 'Beer-Lambert average-intensity, variable rho in source';
save('fdtd_temperature_data.mat','T_snapshots_K','z_m', ...
    'timeSamples_s','energies_J','Dtrue_m2s','predictedDepth_um', ...
    'T0','Tv','L','dz','dt','tEnd','Dthermal','R','alpha', ...
    'Cp','rho0','PRR','spotD','source_model');

% Sanity checks for downstream work.
assert(size(T_snapshots_K,1) == numel(z_m), 'Depth axis mismatch');
assert(size(T_snapshots_K,2) == numel(timeSamples_s), 'Time axis mismatch');
assert(size(T_snapshots_K,3) == numel(energies_J), 'Energy axis mismatch');
assert(all(isfinite(T_snapshots_K(:))), 'Temperature data contains nonfinite values');
assert(max(abs(squeeze(T_snapshots_K(1,:,:)) - Tsurface),[], 'all') < 1e-9, ...
    'Saved surface data do not agree with plotted surface data');

fprintf('\nSaved fdtd_temperature_data.mat\n');
fprintf('Grid: %d depths x %d times x %d laser energies\n', ...
    size(T_snapshots_K,1),size(T_snapshots_K,2),size(T_snapshots_K,3));
fprintf('Reference D = %.6e m^2/s\n',Dtrue_m2s);
fprintf('T range: %.2f K to %.2f K\n',min(T_snapshots_K(:)),max(T_snapshots_K(:)));
fprintf('These are simulated temperatures, NOT the nine overlap-case measurements.\n');