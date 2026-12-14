%% Assignment 3: Two-temperature model of a 50 nm gold film
% Advanced Manufacturing Processes, ISE 540:573
% Run this entire script. Base MATLAB only; no PDE Toolbox is required.
%
% MODEL (SI units):
% gamma*Te*dTe/dt = d/dz(Ke*dTe/dz) - G*(Te-Tl) + S
% D*Tl^3*dTl/dt   = G*(Te-Tl)
% Ke = K0*Te/Tl; Kl = 0; initially Te = Tl = 300 K.
% Both film surfaces are insulated. z=0 is the illuminated front surface.
%
% METHOD: conservative spatial finite differences, with half-width boundary
% volumes, and ode15s for stiff time integration (NOT forward Euler in time).
% Time is passed to ode15s in ps to avoid extremely small time coordinates.
% Output sampling is independent of the solver's adaptive internal steps.
%
% SOURCE NOTES / ASSUMPTIONS:
% 1. Assignment #3 supplies gamma, D, K0, G, Lp, thickness and pulse settings.
% 2. Ozel's supplied TTM notes, p. 2, supply R=0.95.
% 3. F=400 J/m^2 is treated as INCIDENT fluence, consistent with F=1.0645*tau*I0.
%    Assignment Eq. (10) omits (1-R) in its numerical substitution. If the
%    professor instead intends ABSORBED fluence, set p.fluenceIsAbsorbed=true.
%    Here 'absorbed' means incident fluence times (1-R), BEFORE the finite
%    film absorption factor (1-exp(-L/Lp)); it is not total energy in the film.
% 4. The source has units W/m^3, and intensity has units W/m^2.
% 5. The printed discrete flux, Eq. (15), is undefined for an initially
%    uniform lattice temperature. Use Fourier flux with face-averaged Ke.
%    Apply the flux divergence once; do not divide by dz an extra time.
% 6. Keep the ASSIGNED Cl=D*Tl^3 law. It is a simplified prescribed law,
%    not a validated gold heat capacity across this temperature range.
% 7. This is the assignment's continuum TTM, not a reproduction of the
%    atomistic-continuum simulations of Ivanov & Zhigilei (2003). Their Au
%    model uses G=2.1e16 and uniform deposition to represent ballistic
%    transport; the assignment specifies G=2.6e16 and exponential deposition.
% 8. No latent heat, phase fraction, evaporation, recoil, or moving surface
%    is included. Temperature curves alone do not establish melt/ablation depth.
%
% References supplied with the assignment:
% Ivanov & Zhigilei, Physical Review B 68, 064114 (2003), Secs. II and IV.
% Ozel, Ultrashort-Laser Processing-TwoTemperature Model, pp. 1-3.
% Chichkov et al., Applied Physics A 63, 109-115 (1996), Sec. 1.

clear; clc; close all;

%% 1. Physical parameters
p.L = 50e-9;                 % Film thickness [m]
p.tau = 200e-15;             % Intensity FWHM pulse duration [s]
p.F = 400;                   % Fluence [J/m^2], convention selected below
p.R = 0.95;                  % Reflectivity, from supplied lecture notes
p.fluenceIsAbsorbed = false;
p.Lp = 15.3e-9;              % Optical absorption depth [m]
p.gamma = 71;                % Ce = gamma*Te [J/(m^3 K)]
p.D = 2.08e-4;               % Cl = D*Tl^3 [J/(m^3 K)]
p.K0 = 318;                  % Ke = K0*Te/Tl [W/(m K)]
p.G = 2.6e16;                % Electron-lattice coupling [W/(m^3 K)]
p.T0 = 300;                  % Initial temperature [K]
p.sigma = p.tau/sqrt(8*log(2));
p.tPeak = 2*p.tau;           % Laser peak at 0.4 ps; initial time is 0

% sqrt(pi/(4*log(2))) = 1.064467..., rounded to 1.0645 in the handout.
% Use the exact Gaussian integral so the specified fluence is normalized.
if p.fluenceIsAbsorbed
    p.FafterReflection = p.F;
    fluenceLabel = 'absorbed before finite-thickness attenuation';
else
    p.FafterReflection = (1-p.R)*p.F;
    fluenceLabel = 'incident';
end
p.IabsorbedPeak = p.FafterReflection/(sqrt(2*pi)*p.sigma); % [W/m^2]

%% 2. Numerical settings
nz = 51;                    % 1 nm spacing, includes z=0 and z=L
tEnd_ps = 40;
tSplit_ps = 2;              % Resolve the short pulse, then allow larger steps
tOut_ps = unique([linspace(0,tSplit_ps,1001), ...
                  linspace(tSplit_ps,tEnd_ps,1901)]).';
relTol = 1e-7;
absTol = 1e-5;               % Temperature absolute tolerance [K]
runChecks = true;           % Mesh refinement and tighter time integration

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
% Keep all regenerated outputs in the project's results folder.
outDir = fullfile(fileparts(scriptDir),'results');
if ~exist(outDir,'dir'), mkdir(outDir); end

%% 3. Solve the coupled equations
fprintf('Au TTM: %.0f nm film, %.0f fs pulse, F=%.1f J/m^2 (%s)\n', ...
    p.L*1e9,p.tau*1e15,p.F,fluenceLabel);
tic;
r = solveTTM(p,nz,tOut_ps,tSplit_ps,relTol,absTol,1);
elapsed_s = toc;
Te = r.Te; Tl = r.Tl; z = r.z; t_ps = r.t_ps;

%% 4. Energy and temperature diagnostics
% Since Ce and Cl vary with temperature, integrate them to obtain energy:
% ue = gamma/2*(Te^2-T0^2), ul = D/4*(Tl^4-T0^4).
energyDensity = 0.5*p.gamma*(Te.^2-p.T0^2) + ...
                0.25*p.D*(Tl.^4-p.T0^4);
storedEnergy = energyDensity*r.weights;             % [J/m^2]
timeFraction = 0.5*(erf((t_ps*1e-12-p.tPeak)/(sqrt(2)*p.sigma)) ...
                     - erf(-p.tPeak/(sqrt(2)*p.sigma)));
inputEnergy = p.FafterReflection*(1-exp(-p.L/p.Lp))*timeFraction;
energyError_pct = 100*max(abs(storedEnergy-inputEnergy))/inputEnergy(end);

[peakTeFront,iFront] = max(Te(:,1));
[peakTeRear,iRear] = max(Te(:,end));
Teq = fzero(@(T) p.L*(0.5*p.gamma*(T^2-p.T0^2) + ...
    0.25*p.D*(T^4-p.T0^4))-inputEnergy(end), [p.T0,1e5]);

fprintf('Run time: %.2f s\n',elapsed_s);
fprintf('Peak absorbed intensity: %.6g W/m^2\n',p.IabsorbedPeak);
fprintf('Energy deposited inside film: %.6f J/m^2\n',inputEnergy(end));
fprintf('Front peak Te: %.3f K at %.4f ps\n',peakTeFront,t_ps(iFront));
fprintf('Rear  peak Te: %.3f K at %.4f ps\n',peakTeRear,t_ps(iRear));
fprintf('Final Tl, front/rear: %.3f / %.3f K\n',Tl(end,1),Tl(end,end));
fprintf('Maximum final |Te-Tl|: %.6f K\n',max(abs(Te(end,:)-Tl(end,:))));
fprintf('Long-time equilibrium from energy balance: %.3f K\n',Teq);
fprintf('Maximum energy residual / final input: %.6g %%\n',energyError_pct);
if energyError_pct > 0.1
    warning('Energy residual exceeds 0.1 percent. Tighten solver tolerances.');
end

%% 5. Numerical convergence checks
checks = struct();
if runChecks
    fprintf('\nChecking 0.5 nm mesh and tighter time integration...\n');
    fine = solveTTM(p,2*nz-1,tOut_ps,tSplit_ps,relTol,absTol,1);
    tight = solveTTM(p,nz,tOut_ps,tSplit_ps,relTol/10,absTol/10,0.5);
    baseCurves = [Te(:,[1 end]),Tl(:,[1 end])];
    fineCurves = [fine.Te(:,[1 end]),fine.Tl(:,[1 end])];
    tightCurves = [tight.Te(:,[1 end]),tight.Tl(:,[1 end])];
    checks.meshMaxDifference_K = max(abs(baseCurves-fineCurves),[],1);
    checks.timeMaxDifference_K = max(abs(baseCurves-tightCurves),[],1);
    curveNames = {'Te_front';'Te_rear';'Tl_front';'Tl_rear'};
    convergence = table(curveNames,checks.meshMaxDifference_K.', ...
        checks.timeMaxDifference_K.','VariableNames', ...
        {'Curve','Mesh_max_difference_K','Time_max_difference_K'});
    disp(convergence);
    writetable(convergence,fullfile(outDir,'convergence.csv'));
end

%% 6. Required front/rear temperature plot
fig1 = figure('Color','w','Position',[100 100 1000 600]);
plot(t_ps,Te(:,1),'r-','LineWidth',1.8); hold on;
plot(t_ps,Te(:,end),'r--','LineWidth',1.8);
plot(t_ps,Tl(:,1),'b-','LineWidth',1.8);
plot(t_ps,Tl(:,end),'b--','LineWidth',1.8);
grid on; box on; xlim([0 tEnd_ps]);
xlabel('Time [ps]'); ylabel('Temperature [K]');
title('Two-temperature model: 50 nm Au film, 200 fs pulse');
legend('T_e front (z = 0)','T_e rear (z = 50 nm)', ...
       'T_l front (z = 0)','T_l rear (z = 50 nm)','Location','best');
set(gca,'FontSize',12);
exportgraphics(fig1,fullfile(outDir,'temperature_transients.png'),'Resolution',300);
savefig(fig1,fullfile(outDir,'temperature_transients.fig'));

%% 7. Early-time detail and depth/time fields
fig2 = figure('Color','w','Position',[120 120 1000 600]);
plot(t_ps,Te(:,1),'r-',t_ps,Te(:,end),'r--', ...
     t_ps,Tl(:,1),'b-',t_ps,Tl(:,end),'b--','LineWidth',1.8);
grid on; box on; xlim([0 2]);
xlabel('Time [ps]'); ylabel('Temperature [K]');
title('Early-time response during and after the laser pulse');
legend('T_e front','T_e rear','T_l front','T_l rear','Location','best');
set(gca,'FontSize',12);
exportgraphics(fig2,fullfile(outDir,'early_time.png'),'Resolution',300);

fig3 = figure('Color','w','Position',[140 140 1100 470]);
tiledlayout(1,2);
nexttile;
surf(t_ps,z*1e9,Te.','EdgeColor','none'); view(2); axis tight; colorbar;
xlabel('Time [ps]'); ylabel('Depth [nm]'); title('Electron temperature [K]');
nexttile;
surf(t_ps,z*1e9,Tl.','EdgeColor','none'); view(2); axis tight; colorbar;
xlabel('Time [ps]'); ylabel('Depth [nm]'); title('Lattice temperature [K]');
exportgraphics(fig3,fullfile(outDir,'temperature_fields.png'),'Resolution',300);

%% 8. Save data for the report
temperatureTable = table(t_ps,Te(:,1),Te(:,end),Tl(:,1),Tl(:,end), ...
    inputEnergy,storedEnergy,'VariableNames',{'Time_ps','Te_front_K', ...
    'Te_rear_K','Tl_front_K','Tl_rear_K','Input_J_m2','Stored_J_m2'});
writetable(temperatureTable,fullfile(outDir,'temperature_history.csv'));
save(fullfile(outDir,'Assignment3_Au_TTM_results.mat'), ...
    'p','z','t_ps','Te','Tl','inputEnergy','storedEnergy','energyError_pct', ...
    'Teq','checks','relTol','absTol');
fprintf('\nFigures and data saved to:\n%s\n',outDir);

%% Local functions
function r = solveTTM(p,nz,tOut_ps,tSplit_ps,relTol,absTol,stepScale)
    z = linspace(0,p.L,nz).';
    dz = z(2)-z(1);
    weights = dz*ones(nz,1);
    weights([1 end]) = dz/2;

    % Node-centered volumes: boundary volumes have half the interior width.
    % Integrate exp(-z/Lp)/Lp exactly within each volume. This avoids a
    % mesh-dependent error in the total deposited laser energy.
    faces = [0; (z(1:end-1)+z(2:end))/2; p.L];
    absorption = (exp(-faces(1:end-1)/p.Lp) ...
                  -exp(-faces(2:end)/p.Lp))./weights;

    % Electron equation depends on neighboring Te and Tl through Ke.
    % Lattice equation depends on local Te and Tl only.
    band = spdiags(ones(nz,3),-1:1,nz,nz);
    pattern = [band,band; speye(nz),speye(nz)];
    opts = odeset('RelTol',relTol,'AbsTol',absTol,'JPattern',pattern, ...
                  'InitialStep',1e-6*stepScale);
    rhs = @(time_ps,Y) ttmRHS(time_ps,Y,p,nz,dz,weights,absorption);
    Y0 = p.T0*ones(2*nz,1);
    times1 = tOut_ps(tOut_ps<=tSplit_ps);
    times2 = tOut_ps(tOut_ps>=tSplit_ps);
    [t1,Y1] = ode15s(rhs,times1,Y0,odeset(opts,'MaxStep',0.01*stepScale));
    [t2,Y2] = ode15s(rhs,times2,Y1(end,:).', ...
                     odeset(opts,'MaxStep',0.2*stepScale));
    Y = [Y1;Y2(2:end,:)];
    assert(all(isfinite(Y(:))) && all(Y(:)>0), ...
        'Nonphysical or nonfinite temperatures; inspect numerical settings.');
    r.t_ps = [t1;t2(2:end)];
    r.Te = Y(:,1:nz); r.Tl = Y(:,nz+1:end);
    r.z = z; r.weights = weights;
end

function dYdt_ps = ttmRHS(time_ps,Y,p,nz,dz,weights,absorption)
    Te = Y(1:nz); Tl = Y(nz+1:end);
    Ce = p.gamma*Te;
    Cl = p.D*Tl.^3;
    Ke = p.K0*Te./Tl;
    Kface = 0.5*(Ke(1:end-1)+Ke(2:end));

    % Physical heat flux q = -Ke*dTe/dz [W/m^2]; zero at both surfaces.
    q = [0; -Kface.*diff(Te)/dz; 0];
    conduction = -diff(q)./weights;          % -dq/dz [W/m^3]
    coupling = p.G*(Te-Tl);                 % Equal/opposite energy exchange
    gaussian = exp(-0.5*((time_ps*1e-12-p.tPeak)/p.sigma)^2);
    source = p.IabsorbedPeak*gaussian*absorption;

    dTe = (conduction-coupling+source)./Ce;  % [K/s]
    dTl = coupling./Cl;                     % [K/s], Kl=0
    dYdt_ps = 1e-12*[dTe;dTl];              % Convert to [K/ps]
end
