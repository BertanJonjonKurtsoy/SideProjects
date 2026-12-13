%% Kurtsoy | 2D pulsed-laser FDTD and single-pulse surface response
%  +--------------------------------------------+
%  |                                            |         |
%  |  K   K U   U RRRR  TTTTT  SSSS  OOO  Y   Y |         |
%  |  K  K  U   U R   R   T   S     O   O  Y Y  |         |
%  |  KKK   U   U RRRR    T    SSS  O   O   Y   |         |
%  |  K  K  U   U R  R    T       S O   O   Y   |         v
%  |  K   K  UUU  R   R   T   SSSS   OOO    Y   |     ----*----
%  |                                            |     /////////
%  +--------------------------------------------+

clear; close all;
out = fullfile(fileparts(mfilename('fullpath')),'Results_V2');
if ~isfolder(out), mkdir(out); end

%% 1. Define the laser, material, and two surface geometries
p = struct('c',299792458,'lambda',1064e-9,'epsInf',2.2, ...
    'gamma',1e14,'fixedWp',1.5e16,'fieldFwhm',32e-15, ...
    'pulseCenter',65e-15,'endTime',175e-15,'carrierSampleTime',120e-15, ...
    'sourcePosition',-1.4e-6,'beamWidth',5.5e-6,'pmlWidth',0.8e-6, ...
    'defectDepth',40e-9,'defectSigma',160e-9, ...
    'averagePower',1.1,'repRate',50e3,'waist',40e-6);
p.omega = 2*pi*p.c/p.lambda;
p.dy = p.lambda/160;
p.halfWidth = 7.98e-6;
p.profileHalfWidth = 3e-6;
p.opticalDepth = 0.15e-6;
p.thermalDepth = 0.80e-6;
flatSurface = @(x) zeros(size(x));
defectSurface = @(x) p.defectDepth*exp(-0.5*(x/p.defectSigma).^2);
coarse = makeGrid(p,20);
fine = makeGrid(p,40);

%% 2. Calibrate the incident pulse on the production grid
% The 40 um spot is interpreted as a Gaussian 1/e^2 fluence radius.
% The short model pulse matches the inferred fluence of the assignment
% source, while its peak field differs from that of the 5 ns pulse.
calibration = calibratePulse(fine,p,out);

%% 3. Isolate optical scattering and check lateral resolution
% The fixed Drude material is a prescribed optically excited state. This
% linear baseline isolates scattering and is separate from the carrier model.
[coarseOptics,coarseMetrics] = opticalComparison(coarse,p,flatSurface,defectSurface,out,'Optical_Coarse');
[fineOptics,fineMetrics] = opticalComparison(fine,p,flatSurface,defectSurface,out,'Optical_Refined');
gridCheck = struct('coarse_dx_nm',coarseMetrics.dx_nm, ...
    'fine_dx_nm',fineMetrics.dx_nm, ...
    'coarse_flank_rms_percent',[coarseMetrics.left.rmsPercent,coarseMetrics.right.rmsPercent], ...
    'fine_flank_rms_percent',[fineMetrics.left.rmsPercent,fineMetrics.right.rmsPercent], ...
    'coarse_fft_peak_cycles_per_um',[coarseMetrics.left.fftPeakCyclesPerUm,coarseMetrics.right.fftPeakCyclesPerUm], ...
    'fine_fft_peak_cycles_per_um',[fineMetrics.left.fftPeakCyclesPerUm,fineMetrics.right.fftPeakCyclesPerUm]);
writeJson(fullfile(out,'Grid_Comparison.json'),gridCheck);

%% 4. Evolve the free carriers and account for optical energy losses
% Smith et al., SPIE 68730U (2008), Eq. 7, supply the 1064 nm rate model.
% https://as-photonics.com/publication_files/OpticalDamage/spie_2008.pdf
% Its ps/ns coefficients are extrapolated to this exploratory 32 fs pulse.
eps0 = 1/(4*pi*1e-7*p.c^2);
ncr = eps0*9.1093837e-31*p.omega^2/(1.602176634e-19)^2;
material = struct('w',p.omega,'scale',calibration.source_multiplier,'ncr',ncr, ...
    'gamma',p.gamma,'alpha',6.1e-4,'beta',1e-99,'tau',250e-15, ...
    'cap',2.1e28/ncr,'ionEnergy',8*1.054571817e-34*p.omega, ...
    'sampleTime',p.carrierSampleTime);
assert(fine.dt*hypot(2*p.c*hypot(1/fine.dx,1/fine.dy),p.omega*sqrt(material.cap)) < 2, ...
    'The coupled-grid timestep exceeds the stability bound.');
depth = find(fine.y >= fine.dy/2 & fine.y <= p.thermalDepth);
fprintf('Coupled FDTD: flat surface (%d steps)\n',numel(fine.t));
flat = coupledMarch(fine.x,fine.y,fine.dt,p.c,p.epsInf,material, ...
    p.pmlWidth,fine.sourceRow,fine.beam,fine.source,fine.roi,depth,flatSurface);
fprintf('Coupled FDTD: indented surface (%d steps)\n',numel(fine.t));
defect = coupledMarch(fine.x,fine.y,fine.dt,p.c,p.epsInf,material, ...
    p.pmlWidth,fine.sourceRow,fine.beam,fine.source,fine.roi,depth,defectSurface);
xM = fine.xh(fine.roi);
yM = fine.y(depth);
defectSurfaceM = defectSurface(xM);
densityMetrics = saveComparison(fine,p,yM,defectSurfaceM,flat.density,defect.density, ...
    out,'Carrier_Density',sprintf('Carrier density N_e/N_{cr} at %.1f fs',flat.sampleFs),'Ne_over_Ncr');
densityMetrics.snapshot_time_fs = flat.sampleFs;
densityMetrics.vacuum_critical_density_m3 = ncr;
densityMetrics.peak_density_ratio = [flat.peakDensity,defect.peakDensity];
writeJson(fullfile(out,'Carrier_Density.json'),densityMetrics);

energyMetrics = saveComparison(fine,p,yM,defectSurfaceM,flat.energy,defect.energy, ...
    out,'Deposited_Energy','Integrated optical energy deposition (J/m^3)','J_m3');
energyMetrics.integration_end_fs = fine.t(end)*1e15;
layerDepth = (2:15)*fine.dy;
layerSurfaces = {flatSurface(xM),defectSurfaceM};
coupledResults = {flat,defect};
for j = 1:2
    layerTotal = mean(trapz(layerDepth,sampleDepth(yM,layerDepth,layerSurfaces{j},coupledResults{j}.energy),1));
    layerIonization = mean(trapz(layerDepth,sampleDepth(yM,layerDepth,layerSurfaces{j},coupledResults{j}.ionization),1));
    energyMetrics.layer_mean_J_m2(j) = layerTotal;
    energyMetrics.layer_ionization_fraction(j) = layerIonization/layerTotal;
end
energyMetrics.layer_depth_range_nm = layerDepth([1,end])*1e9;
energyMetrics.geometry_order = {'flat','indentation'};
writeJson(fullfile(out,'Deposited_Energy.json'),energyMetrics);

%% 5. Convert deposited energy to temperature and calculate surface recession
% Constant-property thermal diffusion and evaporation are a single-pulse
% screening model. Flow, densification, nonthermal damage, and pulse-to-pulse
% feedback are outside this closure.
thermalInput = struct('xM',xM,'yM',yM,'flatSurfaceM',flatSurface(xM), ...
    'defectSurfaceM',defectSurfaceM,'flat',flat,'defect',defect, ...
    'incidentFluenceJm2',calibration.target_fluence_J_cm2*1e4);
thermalResults = thermalSurface(thermalInput,out);
save(fullfile(out,'Simulation_Data.mat'),'p','calibration','gridCheck', ...
    'coarseOptics','fineOptics','densityMetrics','energyMetrics','thermalInput','thermalResults');
fprintf('Completed all stages. Results saved to %s\n',out);

%% Model and analysis functions
function g = makeGrid(p,pointsPerWavelength)
    g.dx = p.lambda/pointsPerWavelength;
    g.dy = p.dy;
    g.dt = 0.94/(p.c*hypot(1/g.dx,1/g.dy));
    halfCells = round(p.halfWidth/g.dx);
    g.x = (-halfCells:halfCells)*g.dx;
    g.y = (-500:260)*g.dy;
    g.xh = g.x(1:end-1)+g.dx/2;
    g.roi = find(abs(g.xh)<=p.profileHalfWidth);
    g.sourceRow = find(g.y>=p.sourcePosition,1);
    g.t = (1:ceil(p.endTime/g.dt))*g.dt;
    offset = g.t-p.pulseCenter;
    g.source = g.dt*p.omega*sin(p.omega*offset).* ...
        exp(-4*log(2)*(offset/p.fieldFwhm).^2);
    g.beam = exp(-(g.xh/p.beamWidth).^8);
    assert(p.defectDepth>=4*g.dy && p.defectSigma>=2*g.dx, ...
        'The mesh does not resolve the selected indentation.');
end

function metrics = calibratePulse(g,p,out)
    c = p.c;
    Z0 = 4*pi*1e-7*c;
    lambda = p.lambda;
    tau = p.fieldFwhm;
    dt = g.dt;
    dx = g.dx;
    dy = g.dy;
    x = g.x;
    y = g.y;
    xh = g.xh;
    yh = y(1:end-1)+dy/2;
    t = g.t;
    sourceRow = g.sourceRow;
    beam = single(g.beam);
    drive = g.source;
    pmlWidth = p.pmlWidth;
    averagePower = p.averagePower;
    repRate = p.repRate;
    waist = p.waist;
    pulseEnergy = averagePower/repRate;
    targetFluence = 2*pulseEnergy/(pi*waist^2);  % J/m^2

    % Vacuum reference. Fields and source use the refined equal-depth grid.
    % h = Z0*Hz. The material plane is at y = 0 in the subsequent material run.
    planeRow = find(y == 0,1);
    center = [numel(xh)/2,numel(xh)/2+1];
    iy = 2:numel(y)-1;
    ix = 2:numel(x)-1;
    [ax,bx] = damp(pmlRate(x,xh,pmlWidth,c),dt);
    [ay,by] = damp(pmlRate(y,yh,pmlWidth,c)',dt);
    [aEx,bEx] = damp(pmlRate(y,y,pmlWidth,c)',dt);
    [aEy,bEy] = damp(pmlRate(x,x,pmlWidth,c),dt);
    bx = bx*(c/dx);
    by = by*(c/dy);
    bEx = bEx*(c/dy);
    bEy = bEy*(c/dx);
    ex = zeros(numel(y),numel(xh),'single');
    ey = zeros(numel(yh),numel(x),'single');
    hx = zeros(numel(yh),numel(xh),'single');
    hy = hx;
    ePlane = zeros(size(t));
    hPlane = zeros(size(t));
    fprintf('Running vacuum calibration (%d time steps)...\n',numel(t));
    for n = 1:numel(t)
        eBefore = mean(ex(planeRow,center));
        hx = ax.*hx - bx.*diff(ey,1,2);
        hy = ay.*hy + by.*diff(ex,1,1);
        h = hx + hy;
        ex(iy,:) = aEx(iy).*ex(iy,:) + bEx(iy).*diff(h,1,1);
        ey(:,ix) = aEy(ix).*ey(:,ix) - bEy(ix).*diff(h,1,2);
        ex(sourceRow,:) = ex(sourceRow,:) + single(drive(n))*beam;

        % Collocate E and h at y=0 and the half time step for flux.
        ePlane(n) = 0.5*(eBefore + mean(ex(planeRow,center)));
        hPlane(n) = mean(h(planeRow-1:planeRow,center),'all');
    end

    % At the beam center, project onto normal-incidence vacuum characteristics.
    % Positive-y flux is -Ex*Hz. The backward channel checks the projection.
    time = t-dt/2;
    forward = (ePlane-hPlane)/2;
    backward = (ePlane+hPlane)/2;
    referenceFluence = trapz(time,forward.^2)/Z0;
    backwardFluence = trapz(time,backward.^2)/Z0;
    netFluence = -trapz(time,ePlane.*hPlane)/Z0;
    assert(isfinite(referenceFluence) && referenceFluence > 0, ...
        'The incident reference pulse was not detected.');
    assert(backwardFluence/referenceFluence < 0.01, ...
        'Backward component exceeds 1%% of forward fluence.');
    scale = sqrt(targetFluence/referenceFluence);
    [peakField,peakIndex] = max(abs(scale*forward));

    metrics = struct('wavelength_nm',lambda*1e9,'field_envelope_fwhm_fs',tau*1e15, ...
        'average_power_W',averagePower,'repetition_rate_Hz',repRate, ...
        'assumed_gaussian_waist_um',waist*1e6,'pulse_energy_uJ',pulseEnergy*1e6, ...
        'target_fluence_J_cm2',targetFluence/1e4, ...
        'reference_fluence_J_m2',referenceFluence, ...
        'backward_to_forward_fluence_ratio',backwardFluence/referenceFluence, ...
        'net_flux_fluence_J_cm2_after_scaling',scale^2*netFluence/1e4, ...
        'source_multiplier',scale,'incident_peak_field_V_m',peakField, ...
        'peak_arrival_fs',time(peakIndex)*1e15);
    disp(metrics);
    writeJson(fullfile(out,'Calibration.json'),metrics);
    waveform = table(time(:)*1e15,scale*forward(:),scale*backward(:), ...
        'VariableNames',{'time_fs','forward_V_m','backward_V_m'});
    writetable(waveform,fullfile(out,'Incident_Waveform.csv'));
    fprintf('Saved calibration to %s\n',out);
end

function [data,metrics] = opticalComparison(g,p,flatSurface,defectSurface,out,stem)
    wp = p.fixedWp;
    skinDepth = 1/imag((p.omega/p.c)*sqrt(p.epsInf-wp^2/(p.omega*(p.omega+1i*p.gamma))));
    assert(g.dt*hypot(2*p.c*hypot(1/g.dx,1/g.dy),wp)<2 && skinDepth/g.dy>2.5, ...
        'The fixed-Drude grid is unstable or does not resolve the skin depth.');
    depth = find(g.y>=g.dy/2 & g.y<=p.opticalDepth);
    fprintf('%s: flat and indented surfaces (%d steps each)\n',stem,numel(g.t));
    flat = opticalMarch(g.x,g.y,g.dt,p.c,p.epsInf,wp,p.gamma,p.pmlWidth,g.sourceRow, ...
        g.beam,g.source,g.roi,depth,flatSurface);
    defect = opticalMarch(g.x,g.y,g.dt,p.c,p.epsInf,wp,p.gamma,p.pmlWidth,g.sourceRow, ...
        g.beam,g.source,g.roi,depth,defectSurface);
    y = g.y(depth);
    x = g.xh(g.roi);
    surface = defectSurface(x);
    metrics = saveComparison(g,p,y,surface,flat.average,defect.average, ...
        out,stem,'Time-averaged electric-field intensity (V^2/m^2)','V2_m2');
    writeJson(fullfile(out,[stem,'.json']),metrics);
    data = struct('xM',x,'yM',y,'defectSurfaceM',surface, ...
        'flatAverage',flat.average,'defectAverage',defect.average);
end

function result = sampleDepth(y,localDepth,surface,values)
    result = zeros(numel(localDepth),numel(surface));
    for j = 1:numel(surface)
        result(:,j) = interp1(y,values(:,j),localDepth(:)+surface(j),'linear');
    end
    assert(all(isfinite(result),'all'),'Local-depth samples exceed the recorded map.');
end

function metrics = saveComparison(g,p,y,surfaceM,flatValues,defectValues,out,stem,mapTitle,unit)
    dx = g.dx;
    dy = g.dy;
    dt = g.dt;
    defectDepth = p.defectDepth;
    defectSigma = p.defectSigma;
    xUm = g.xh(g.roi)*1e6;
    localDepthM = (2:15)*dy;
    profileDepthM = 8*dy;
    profileRow = 7;
    flatMap = sampleDepth(y,localDepthM,zeros(size(surfaceM)),flatValues);
    defectMap = sampleDepth(y,localDepthM,surfaceM,defectValues);
    flatLine = flatMap(profileRow,:);
    defectLine = defectMap(profileRow,:);
    assert(all(flatLine > 0),'The flat reference profile must be positive.');
    relativePct = 100*(defectLine-flatLine)./flatLine;

    %% Analyze each flank from the defect outward
    % Omit the central indentation (three Gaussian sigma) and the outer
    % 0.3 um of each side of the recorded profile.
    innerUm = 3*defectSigma*1e6;
    outerUm = 2.7;
    leftIndex = find(xUm < -innerUm & xUm >= -outerUm);
    leftIndex = fliplr(leftIndex);
    rightIndex = find(xUm > innerUm & xUm <= outerUm);
    left = flank(-xUm(leftIndex),relativePct(leftIndex),dx*1e6);
    right = flank(xUm(rightIndex),relativePct(rightIndex),dx*1e6);

    %% Plot equal-depth maps, the central comparison, and flank diagnostics
    f = figure('Theme','light','Color','w','Position',[60 60 1260 730]);
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    maps = {flatMap,defectMap};
    mapNames = {'Flat interface','Gaussian indentation'};
    limits = [0 max([flatMap(:);defectMap(:)])];
    for j = 1:2
        nexttile;
        imagesc(xUm,localDepthM*1e9,maps{j});
        set(gca,'YDir','reverse'); clim(limits); colorbar;
        yline(profileDepthM*1e9,'w--');
        xlabel('x (\mum)'); ylabel('Local depth (nm)');
        title(mapNames{j});
    end

    nexttile;
    plot(xUm,relativePct,'LineWidth',1.3);
    xline(-innerUm,'--'); xline(innerUm,'--');
    yline(0,':');
    xlabel('x (\mum)'); ylabel('(Defect - flat) / flat (%)');
    title(sprintf('Equal local depth of %.1f nm',profileDepthM*1e9)); grid on;

    nexttile;
    plotFlank(left,'Left flank');
    nexttile;
    plotFlank(right,'Right flank');

    nexttile;
    plot(left.freq,left.spectrum,right.freq,right.spectrum,'LineWidth',1.4);
    xline(1/left.windowUm,':','1 cycle / flank');
    xlabel('Spatial frequency (cycles/\mum)'); ylabel('Amplitude (%)');
    title('Flank spectra after linear detrending');
    legend('Left','Right','Location','best'); xlim([0 5]); grid on;
    sgtitle([mapTitle,' at equal local depth']);
    exportgraphics(f,fullfile(out,[stem,'.png']),'Resolution',200);

    metrics = struct('dx_nm',dx*1e9,'dy_nm',dy*1e9,'dt_fs',dt*1e15, ...
        'profile_local_depth_nm',profileDepthM*1e9, ...
        'defect_depth_nm',defectDepth*1e9, ...
        'flank_inner_um',innerUm,'flank_outer_um',outerUm, ...
        'center_defect_to_flat_ratio',mean(defectLine(abs(xUm)==min(abs(xUm)))./ ...
            flatLine(abs(xUm)==min(abs(xUm)))), ...
        'left',rmfield(left,{'distance','values','freq','spectrum'}), ...
        'right',rmfield(right,{'distance','values','freq','spectrum'}));
    metrics.profile_mean = [mean(flatLine),mean(defectLine)];
    profiles = table(xUm',surfaceM'*1e9,flatLine',defectLine',relativePct', ...
        'VariableNames',{'x_um','surface_nm',['flat_',unit],['defect_',unit],'difference_pct'});
    writetable(profiles,fullfile(out,[stem,'_Profiles.csv']));
end

function r = flank(distance,values,dxUm)
    r.distance = distance;
    r.values = values;
    r.rmsPercent = sqrt(mean(values.^2));
    r.windowUm = numel(distance)*dxUm;

    % The raw extrema show the observed spacing without FFT interpolation.
    peaks = find(values(2:end-1)>values(1:end-2) & ...
        values(2:end-1)>values(3:end))+1;
    troughs = find(values(2:end-1)<values(1:end-2) & ...
        values(2:end-1)<values(3:end))+1;
    r.peakDistancesUm = distance(peaks);
    r.peakPercent = values(peaks);
    r.peakSpacingsUm = diff(r.peakDistancesUm);
    r.troughDistancesUm = distance(troughs);
    r.troughPercent = values(troughs);
    r.troughSpacingsUm = diff(r.troughDistancesUm);

    % Zero padding interpolates the spectrum without improving resolution.
    % Keep the strongest bin as a diagnostic, not as an assigned period.
    count = numel(values);
    window = 0.5-0.5*cos(2*pi*(0:count-1)/(count-1));
    nfft = 2^nextpow2(4*count);
    amplitude = abs(fft(detrend(values(:)).'.*window,nfft));
    bins = 2:nfft/2+1;
    r.freq = (bins-1)/(nfft*dxUm);
    r.spectrum = 2*amplitude(bins)/sum(window);
    [peak,index] = max(r.spectrum);
    r.fftPeakCyclesPerUm = NaN;
    r.fftCyclesInWindow = NaN;
    if peak > 0
        r.fftPeakCyclesPerUm = r.freq(index);
        r.fftCyclesInWindow = r.freq(index)*r.windowUm;
    end
end

function plotFlank(r,label)
    plot(r.distance,r.values,'LineWidth',1.4); hold on;
    plot(r.peakDistancesUm,r.peakPercent,'^','MarkerSize',6);
    plot(r.troughDistancesUm,r.troughPercent,'v','MarkerSize',6);
    yline(0,':'); grid on;
    xlabel('Distance from defect center (\mum)');
    ylabel('(Defect - flat) / flat (%)');
    title(label);
end

function r = opticalMarch(x,y,dt,c,epsInf,wp,gamma,pmlWidth,sourceRow, ...
        beam,source,roi,depth,surface)
    % Normalize magnetic field as h = Z0*Hz and currents as j = J/eps0.
    % Ex lives on (y,x+dx/2), Ey on (y+dy/2,x), h on cell centers.
    nx = numel(x);
    ny = numel(y);
    dx = x(2)-x(1);
    dy = y(2)-y(1);
    yh = y(1:end-1)+dy/2;
    xh = x(1:end-1)+dx/2;
    ex = zeros(ny,nx-1,'single');
    ey = zeros(ny-1,nx,'single');
    hxSplit = zeros(ny-1,nx-1,'single'); % x derivative contribution to h
    hySplit = hxSplit;                  % y derivative contribution to h
    jx = ex;
    jy = ey;
    % Fraction of each Yee electric control interval inside the material.
    % The flat case recovers the original half-filled interface Ex node.
    mx = single(max(0,min(1,(y(:)+dy/2-surface(xh))/dy)));
    my = single(max(0,min(1,(y(2:end)'-surface(x))/dy)));
    erx = 1+(epsInf-1)*mx;
    ery = 1+(epsInf-1)*my;
    [ax,bx] = damp(pmlRate(x,xh,pmlWidth,c),dt);
    [ay,by] = damp(pmlRate(y,yh,pmlWidth,c)',dt);
    [aEx,bEx] = damp(pmlRate(y,y,pmlWidth,c)',dt);
    [aEy,bEy] = damp(pmlRate(x,x,pmlWidth,c),dt);
    bx = bx*(c/dx);
    by = by*(c/dy);
    iy = 2:ny-1;
    ix = 2:nx-1;
    bxE = bEx(iy)./erx(iy,:);
    byE = bEy(ix)./ery(:,ix);
    decay = single(exp(-gamma*dt));
    jxDrive = single(-expm1(-gamma*dt)/gamma*wp^2)*mx;
    jyDrive = single(-expm1(-gamma*dt)/gamma*wp^2)*my;
    r.average = zeros(numel(depth),numel(roi));
    for n = 1:numel(source)
        hxSplit = ax.*hxSplit - bx.*diff(ey,1,2);
        hySplit = ay.*hySplit + by.*diff(ex,1,1);
        h = hxSplit + hySplit;

        if wp ~= 0
            jx = decay*jx + jxDrive.*ex;
            jy = decay*jy + jyDrive.*ey;
        end
        ex(iy,:) = aEx(iy).*ex(iy,:) + bxE.*((c/dy)*diff(h,1,1)-jx(iy,:));
        ey(:,ix) = aEy(ix).*ey(:,ix) + byE.*(-(c/dx)*diff(h,1,2)-jy(:,ix));
        ex(sourceRow,:) = ex(sourceRow,:) + single(source(n)*beam);

        % Interpolate Ey to Ex locations before squaring and accumulating.
        eyAtEx = 0.25*(ey(depth-1,roi)+ey(depth,roi)+ ...
            ey(depth-1,roi+1)+ey(depth,roi+1));
        r.average = r.average + double(ex(depth,roi).^2+eyAtEx.^2);
        if mod(n,250)==0 || n==numel(source)
            assert(all(isfinite(ex),'all') && all(isfinite(ey),'all') && ...
                all(isfinite(h),'all') && max(abs(ex),[],'all') < 100 && ...
                max(abs(ey),[],'all') < 100 && max(abs(h),[],'all') < 100, ...
                'Field stability check failed at step %d.',n);
        end
    end
    r.average = r.average/numel(source);
end

function r = coupledMarch(x,y,dt,c,epsInf,m,pmlWidth,sourceRow, ...
        beam,source,roi,depth,surface)
    % Normalize magnetic field as h = Z0*Hz and currents as j = J/(eps0*source scale).
    % Ex lives on (y,x+dx/2), Ey on (y+dy/2,x), h on cell centers.
    nx = numel(x);
    ny = numel(y);
    dx = x(2)-x(1);
    dy = y(2)-y(1);
    yh = y(1:end-1)+dy/2;
    xh = x(1:end-1)+dx/2;
    ex = zeros(ny,nx-1,'single');
    ey = zeros(ny-1,nx,'single');
    hxSplit = zeros(ny-1,nx-1,'single'); % x derivative contribution to h
    hySplit = hxSplit;                  % y derivative contribution to h
    jx = ex;
    jy = ey;
    % Fraction of each Yee electric control interval inside the material.
    % The flat case recovers the original half-filled interface Ex node.
    mx = single(max(0,min(1,(y(:)+dy/2-surface(xh))/dy)));
    my = single(max(0,min(1,(y(2:end)'-surface(x))/dy)));
    erx = 1+(epsInf-1)*mx;
    ery = 1+(epsInf-1)*my;
    [ax,bx] = damp(pmlRate(x,xh,pmlWidth,c),dt);
    [ay,by] = damp(pmlRate(y,yh,pmlWidth,c)',dt);
    [aEx,bEx] = damp(pmlRate(y,y,pmlWidth,c)',dt);
    [aEy,bEy] = damp(pmlRate(x,x,pmlWidth,c),dt);
    bx = bx*(c/dx);
    by = by*(c/dy);
    iy = 2:ny-1;
    ix = 2:nx-1;
    bxE = bEx(iy)./erx(iy,:);
    byE = bEy(ix)./ery(:,ix);
    % Store normalized density on Ex nodes, with bilinear sampling to Ey.
    first = find(any(mx > 0,2),1);
    rowsX = first:ny-1;
    rowsY = first:ny-1;
    fillX = mx(rowsX,:);
    fillY = my(rowsY,ix);
    q = zeros(numel(rowsX),nx-1,'single');
    avg1 = q;
    avg2 = q;
    loss = q;
    qY = zeros(numel(rowsY),nx-2,'single');
    lossY = qY;
    averageToEy = @(v) 0.25*(v(:,1:end-1)+v(:,2:end)+ ...
        v([2:end,end],1:end-1)+v([2:end,end],2:end));
    decay = single(exp(-m.gamma*dt));
    jDrive = single(-expm1(-m.gamma*dt)/m.gamma*m.w^2);
    stride = 8;
    rateDt = stride*dt;
    smooth = single(1-exp(-rateDt/(1.5*2*pi/m.w)));
    intensityUnit = 1e17;  % W/m^2
    iFactor = single(sqrt(epsInf)*m.scale^2/(4*pi*1e-7*c)/intensityUnit);
    piFactor = single(m.beta*intensityUnit^8/m.ncr);
    avFactor = single(m.alpha*intensityUnit);
    lossFactor = single(m.ionEnergy*m.ncr*sqrt(epsInf)*c/intensityUnit);
    % Observe only the subsurface region, outside all absorbing layers.
    xCols = roi;
    yCols = roi(1):roi(end)+1;
    depthY = depth(1)-1:depth(end);
    localX = depth-first+1;
    localY = depthY-first+1;
    localYCols = yCols-1;  % Ey arrays above use ix=2:nx-1
    eps0ScaleSquared = m.scale^2/(4*pi*1e-7*c^2);
    collisionFactor = eps0ScaleSquared*m.gamma*dt/m.w^2;
    electricFactor = 0.5*eps0ScaleSquared;
    epsX = erx(depth,xCols);
    epsY = ery(depthY,yCols);
    collisionX = zeros(numel(depth),numel(xCols));
    collisionY = zeros(numel(depthY),numel(yCols));
    ionX = collisionX;
    ionY = collisionY;
    sample = round(m.sampleTime/dt);
    r.sampleFs = sample*dt*1e15;
    r.peakDensity = 0;
    nearSurface = y(depth) <= 0.15e-6;
    for n = 1:numel(source)
        hxSplit = ax.*hxSplit - bx.*diff(ey,1,2);
        hySplit = ay.*hySplit + by.*diff(ex,1,1);
        h = hxSplit + hySplit;

        jxOld = jx(depth,xCols);
        jyOld = jy(depthY,yCols);
        jx(rowsX,:) = decay*jx(rowsX,:) + jDrive.*fillX.*q.*ex(rowsX,:);
        jy(rowsY,ix) = decay*jy(rowsY,ix) + jDrive.*fillY.*qY.*ey(rowsY,ix);
        % Midpoint current estimates irreversible Drude collision loss.
        % Do not count reactive work done on the carrier current as heat.
        omegaFractionX = fillX(localX,xCols).*q(localX,xCols);
        omegaFractionY = fillY(localY,localYCols).*qY(localY,localYCols);
        collisionX = collisionX + collisionFactor*collisionWork( ...
            jxOld,jx(depth,xCols),omegaFractionX);
        collisionY = collisionY + collisionFactor*collisionWork( ...
            jyOld,jy(depthY,yCols),omegaFractionY);

        ex(iy,:) = aEx(iy).*ex(iy,:) + bxE.*((c/dy)*diff(h,1,1)-jx(iy,:));
        ey(:,ix) = aEy(ix).*ey(:,ix) + byE.*(-(c/dx)*diff(h,1,2)-jy(:,ix));

        % Apply the photoionization energy sink as an implicit conductivity.
        zx = dt*loss.*fillX./erx(rowsX,:);
        zy = dt*lossY.*fillY./ery(rowsY,ix);
        % Evaluate the actual electric-energy drop of the implicit sink.
        ionX = ionX + electricFactor*ionizationWork( ...
            ex(depth,xCols),epsX,zx(localX,xCols));
        ionY = ionY + electricFactor*ionizationWork( ...
            ey(depthY,yCols),epsY,zy(localY,localYCols));
        ex(rowsX,:) = ex(rowsX,:)./(1+zx);
        ey(rowsY,ix) = ey(rowsY,ix)./(1+zy);
        ex(sourceRow,:) = ex(sourceRow,:) + single(source(n)*beam);

        if mod(n,stride)==0
            eyCenter = 0.25*(ey(rowsY-1,1:end-1)+ey(rowsY-1,2:end)+ ...
                ey(rowsY,1:end-1)+ey(rowsY,2:end));
            eSquared = ex(rowsX,:).^2+eyCenter.^2;
            % Two causal low-pass stages estimate optical-cycle intensity.
            avg1 = avg1 + smooth*(eSquared-avg1);
            avg2 = avg2 + smooth*(avg1-avg2);
            intensity = iFactor*avg2;
            generation = piFactor*intensity.^8;
            born = generation + avFactor*intensity.*q;
            % Implicit depletion and trapping keep the population bounded.
            q = (q+rateDt*born)./(1+rateDt*(born/m.cap+1/m.tau));
            q(fillX==0) = 0;
            loss = lossFactor*generation.*(1-q/m.cap)./max(intensity,single(1e-20));
            qY = averageToEy(q);
            lossY = averageToEy(loss);
            r.peakDensity = max(r.peakDensity,max(q(localX(nearSurface),roi),[],'all'));
            assert(all(isfinite(q),'all') && min(q,[],'all') >= 0 && ...
                max(q,[],'all') <= m.cap,'Carrier density check failed at step %d.',n);
        end
        if n == sample
            r.density = double(q(localX,roi));
        end
        if mod(n,250)==0 || n==numel(source)
            assert(all(isfinite(ex),'all') && all(isfinite(ey),'all') && ...
                all(isfinite(h),'all') && max(abs(ex),[],'all') < 100 && ...
                max(abs(ey),[],'all') < 100 && max(abs(h),[],'all') < 100, ...
                'Field stability check failed at step %d.',n);
        end
    end
    r.ionization = ionX + toEx(ionY);
    r.collisions = collisionX + toEx(collisionY);
    r.energy = r.collisions + r.ionization;
    assert(all(isfinite(r.energy),'all') && all(r.energy >= 0,'all'), ...
        'Deposited energy must be finite and nonnegative.');
end

function energy = collisionWork(jOld,jNew,qEffective)
    jMid = 0.5*(double(jOld)+double(jNew));
    energy = zeros(size(jMid));
    active = qEffective > 0;
    energy(active) = jMid(active).^2./double(qEffective(active));
end

function energy = ionizationWork(e,er,z)
    z = double(z);
    energy = double(er).*double(e).^2.*z.*(2+z)./(1+z).^2;
end

function sampled = toEx(yComponent)
    sampled = 0.25*(yComponent(1:end-1,1:end-1)+yComponent(2:end,1:end-1)+ ...
        yComponent(1:end-1,2:end)+yComponent(2:end,2:end));
end

function results = thermalSurface(data,out)
    x = data.xM;
    y = data.yM;
    dx = x(2)-x(1);
    dz = y(2)-y(1);
    z = ((1:108)-0.5)*dz;  % local-depth cell centers, about 0.72 um total

    % Constant-property thermal screen (fused silica).
    % Volumetric heat capacity and diffusivity: https://pmc.ncbi.nlm.nih.gov/articles/PMC11901963/
    % Evaporation temperature context: https://pubmed.ncbi.nlm.nih.gov/22274500/
    % Room-to-vapor enthalpy: https://pubmed.ncbi.nlm.nih.gov/26479800/
    p = struct('ambient',293.15,'capacity',1.6e6,'diffusivity',8e-7, ...
        'density',2201,'vaporEnthalpy',12e6,'thresholds',[2800,3000,3500], ...
        'endTime',1e-9,'dt',5e-12);
    primary = find(p.thresholds==3000,1);
    assert(2*p.diffusivity*p.dt*(1/dx^2+1/dz^2) < 1,'Unstable thermal step.');

    % Convert optical deposition to a lattice-temperature estimate
    % Treat the two heating assumptions as sensitivity cases. Collision energy
    % is assigned to the lattice in both. The all-energy case also thermalizes
    % the photoionization sink instantly and gives the hotter estimate.
    surfaces = {data.flatSurfaceM,data.defectSurfaceM};
    energyMaps = {data.flat,data.defect};
    thermal = cell(2,2);
    for g = 1:2
        collisionHeat = sampleSolid(y,z,surfaces{g},energyMaps{g}.collisions);
        totalHeat = sampleSolid(y,z,surfaces{g},energyMaps{g}.energy);
        assert(all(isfinite(totalHeat),'all') && all(collisionHeat>=0,'all') && ...
            all(totalHeat>=collisionHeat,'all'),'Invalid optical energy map.');
        thermal{g,1} = diffuse(collisionHeat,p,dx,dz);
        thermal{g,2} = diffuse(totalHeat,p,dx,dz);
    end

    % Estimate permanent recession after the pulse
    % For each thermal frame, calculate the maximum evaporation depth that
    % surface-connected hot cells can supply with their excess sensible energy.
    % Keep the maximum over time, without summing frames or implying kinetics.
    for g = 1:2
        for h = 1:2
            thermal{g,h}.removedM = recession(thermal{g,h}.history,p,dz);
        end
    end

    % Output temperatures and post-pulse surface profiles
    xUm = x*1e6;
    depthNm = z*1e9;
    f = figure('Theme','light','Color','w','Position',[60 60 1200 700]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    hot = max([thermal{1,2}.peakTemperatureK,thermal{2,2}.peakTemperatureK]);
    labels = {'Flat surface','Indented surface'};
    for g = 1:2
        nexttile;
        imagesc(xUm,depthNm,thermal{g,2}.history(:,:,1));
        set(gca,'YDir','reverse');
        clim([p.ambient hot]); cb = colorbar; ylabel(cb,'Temperature (K)');
        xlabel('x (\mum)'); ylabel('Local depth (nm)');
        title([labels{g},' after instantaneous heating']);
    end

    nexttile;
    plot(xUm,thermal{1,1}.peakSurfaceK,xUm,thermal{2,1}.peakSurfaceK, ...
        xUm,thermal{1,2}.peakSurfaceK,xUm,thermal{2,2}.peakSurfaceK,'LineWidth',1.3);
    yline(p.thresholds(primary),'k--','3000 K criterion');
    xlabel('x (\mum)'); ylabel('Peak surface-cell temperature (K)'); grid on;
    legend('Flat: collisions','Defect: collisions','Flat: all energy','Defect: all energy', ...
        'Location','best');
    title('Peak temperatures versus removal criterion');

    nexttile;
    plot(xUm,data.flatSurfaceM*1e9,'k--',xUm,data.defectSurfaceM*1e9,'Color',[0.3 0.3 0.3]);
    hold on;
    plot(xUm,(data.flatSurfaceM+thermal{1,2}.removedM(primary,:))*1e9, ...
        xUm,(data.defectSurfaceM+thermal{2,2}.removedM(primary,:))*1e9,'LineWidth',1.5);
    set(gca,'YDir','reverse');
    xlabel('x (\mum)'); ylabel('Surface position (nm)'); grid on;
    legend('Flat initial','Defect initial','Flat after pulse','Defect after pulse','Location','best');
    title('Surface profile after modeled removal');
    sgtitle('Single pulse thermal and surface-removal screen');
    exportgraphics(f,fullfile(out,'Thermal_Surface.png'),'Resolution',200);

    results = struct('incident_fluence_J_cm2',data.incidentFluenceJm2/1e4, ...
        'ambient_K',p.ambient,'thermal_duration_ns',p.endTime*1e9, ...
        'thresholds_K',p.thresholds,'peak_surface_K',zeros(2), ...
        'peak_anywhere_K',zeros(2),'max_recession_nm',zeros(2,2,numel(p.thresholds)), ...
        'column_order',{{'collision energy','collision + ionization energy'}}, ...
        'row_order',{{'flat','indentation'}});
    for g = 1:2
        for h = 1:2
            r = thermal{g,h};
            results.peak_surface_K(g,h) = max(r.peakSurfaceK);
            results.peak_anywhere_K(g,h) = r.peakTemperatureK;
            results.max_recession_nm(g,h,:) = reshape(max(r.removedM,[],2)*1e9,1,1,[]);
        end
    end
    disp(results);
    disp('Maximum recession (nm): rows flat/defect, columns collision/all energy');
    for k = 1:numel(p.thresholds)
        fprintf('Threshold %.0f K:\n',p.thresholds(k));
        disp(results.max_recession_nm(:,:,k));
    end
    writeJson(fullfile(out,'Thermal_Surface.json'),results);
    for g = 1:2
        for h = 1:2
            r = thermal{g,h};
            r.initialK = r.history(:,:,1);
            r.finalK = r.history(:,:,end);
            thermal{g,h} = rmfield(r,'history');
        end
    end
    save(fullfile(out,'Thermal_Maps.mat'),'x','z','p','thermal','surfaces');
    profiles = table(xUm',data.flatSurfaceM'*1e9,data.defectSurfaceM'*1e9, ...
        thermal{1,2}.peakSurfaceK',thermal{2,2}.peakSurfaceK', ...
        thermal{1,2}.removedM(primary,:)'*1e9,thermal{2,2}.removedM(primary,:)'*1e9, ...
        (data.flatSurfaceM+thermal{1,2}.removedM(primary,:))'*1e9, ...
        (data.defectSurfaceM+thermal{2,2}.removedM(primary,:))'*1e9, ...
        'VariableNames',{'x_um','flat_initial_nm','defect_initial_nm', ...
        'flat_peak_surface_K','defect_peak_surface_K','flat_removed_nm', ...
        'defect_removed_nm','flat_final_nm','defect_final_nm'});
    writetable(profiles,fullfile(out,'Surface_Profiles.csv'));
    fprintf('Saved thermal and surface results to %s\n',out);
end

function sampled = sampleSolid(y,z,surface,energy)
    sampled = zeros(numel(z),numel(surface));
    for j = 1:numel(surface)
        % The first fully solid node provides a constant extension to the
        % half-cell next to the surface, where the optical grid is mixed.
        first = find(y>=surface(j)+(y(2)-y(1))/2,1);
        query = max(z(:)+surface(j),y(first));
        sampled(:,j) = interp1(y(first:end),energy(first:end,j),query,'linear');
    end
end

function r = diffuse(energy,p,dx,dz)
    % Approximate conduction on a rectified shallow-slope depth grid.
    % Insulated boundaries; the 1 ns diffusion distance is small compared
    % with the window. Initial heat transfer to the lattice is instantaneous.
    excess = energy/p.capacity;
    n = round(p.endTime/p.dt);
    r.history = zeros([size(excess),n+1]);
    r.history(:,:,1) = excess+p.ambient;
    initialSum = sum(excess,'all');
    initialMax = max(excess,[],'all');
    for k = 1:n
        fx = diff(excess,1,2);
        fz = diff(excess,1,1);
        deltaX = diff([zeros(size(excess,1),1),fx,zeros(size(excess,1),1)],1,2);
        deltaZ = diff([zeros(1,size(excess,2));fz;zeros(1,size(excess,2))],1,1);
        excess = excess+p.diffusivity*p.dt*(deltaX/dx^2+deltaZ/dz^2);
        r.history(:,:,k+1) = excess+p.ambient;
    end
    assert(abs(sum(excess,'all')-initialSum)<=1e-10*max(initialSum,1), ...
        'Insulated conduction must conserve thermal energy.');
    assert(min(excess,[],'all')>=0 && max(excess,[],'all')<=initialMax+1e-8, ...
        'Diffusion produced a new temperature extremum.');
    r.peakTemperatureK = max(r.history,[],'all');
    r.peakSurfaceK = reshape(max(r.history(1,:,:),[],3),1,[]);
end

function removed = recession(history,p,dz)
    removed = zeros(numel(p.thresholds),size(history,2));
    for k = 1:numel(p.thresholds)
        threshold = p.thresholds(k);
        residualEnthalpy = p.density*p.vaporEnthalpy-p.capacity*(threshold-p.ambient);
        assert(residualEnthalpy>0,'Removal enthalpy must exceed sensible heating.');
        for n = 1:size(history,3)
            T = history(:,:,n);
            connected = cumprod(T>=threshold,1);
            eligibleDepth = dz*sum(connected,1);
            surplus = p.capacity*dz*sum(max(T-threshold,0).*connected,1);
            candidate = min(eligibleDepth,surplus/residualEnthalpy);
            removed(k,:) = max(removed(k,:),candidate);
        end
    end
end


function rate = pmlRate(nodes,positions,width,c)
    % Matched electric and magnetic damping rates with a cubic edge ramp.
    if width == 0
        rate = zeros(size(positions));
        return
    end
    edgeDistance = min(positions-nodes(1),nodes(end)-positions);
    rate = (9*c/width)*max(0,1-edgeDistance/width).^3;
end

function [a,b] = damp(rate,dt)
    a = single((1-0.5*dt*rate)./(1+0.5*dt*rate));
    b = single(dt./(1+0.5*dt*rate));
end





function writeJson(path,data)
    fid = fopen(path,'w');
    assert(fid>=0,'Could not open %s for writing.',path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',jsonencode(data,'PrettyPrint',true));
end