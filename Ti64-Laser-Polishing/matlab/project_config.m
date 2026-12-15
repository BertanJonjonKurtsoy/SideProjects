function c = project_config(profile)
% All inputs SI. Default is a NUMERICAL DEMONSTRATION, not a Ma experiment.
if nargin==0, profile='diagnostic'; end
c.label='DEMONSTRATION: assumed laser/coupon/fixture';
c.profile=char(profile); c.dataOrigin='numerical demonstration';
c.outRoot=fullfile(fileparts(mfilename('fullpath')),'results');
c.geom.Lx=240e-6; c.geom.Ly=120e-6; c.geom.Lz=60e-6;
c.mesh.dx=20e-6; c.mesh.dy=20e-6;
c.mesh.depth=[0 .5 1 2 4 8 16 30 60]*1e-6;
c.mat.rho=4400; c.mat.cpS=543; c.mat.cpL=750;
c.mat.kS=13; c.mat.kL=33; c.mat.Lf=286000;
c.mat.Ts=1893.2; c.mat.Tl=1927.2; c.mat.Tref=298.15;
% Ranjan et al. (2023), Table 2. Phase-dependent simplified properties.
% Quintic liquid-fraction smoothing is OUR numerical adaptation.
c.mat.source='https://doi.org/10.1186/s40323-023-00253-z, Table 2';
c.mat.validRange=[298.15 3300]; % assumed working envelope, NOT published validity
c.bc.Tambient=298.15; c.bc.Tfixture=298.15; c.bc.Tinitial=298.15;
c.bc.h=10; c.bc.emissivity=.35; c.bc.hFixture=1000;
c.bc.sigma=5.670374419e-8;
c.laser.Aabs=.35; c.laser.Pavg=5; c.laser.radius=22e-6;
c.laser.frequency=500e3; c.laser.pulseWidth=220e-9;
c.laser.mode='resolved'; % rectangular pulse; width is full ON duration
c.scan.xStart=70e-6; c.scan.xEnd=170e-6; c.scan.y=60e-6;
c.scan.speed=1; c.scan.nPasses=3; c.scan.gap=20e-6;
c.scan.finalCool=40e-6; % gap includes return; same direction each pass
c.time.onSteps=4; c.time.offSteps=4; c.time.coolDt=2e-6;
c.time.averageDt=0.5e-6;
c.solver.relTol=1e-8; c.solver.absTol_W=1e-10;
c.solver.maxNewton=35; c.solver.maxCuts=10; c.solver.minDt=1e-12;
c.solver.maxSteps=100000; c.solver.maxHistoryGB=1;
c.solver.abortTemperature=6000; c.solver.printEvery=100;
c.solver.verbose=true; c.solver.storeHistory=true;
c.metrics.coolHigh=c.mat.Tl; c.metrics.coolLow=c.mat.Ts;
c.verify.relativeTol=.02; c.verify.depthAbsTol=0.1e-6;
c.verify.durationAbsTol=1e-9;
c.surface.enabled=false; c.surface.heightFile='';
c.surface.mu=3.23e-3; c.surface.rhoLiquid=3917;
c.surface.source='Vadali (2013), dissertation, Table 3.1; Eqs. 2.5-2.8';
c.surface.patchHalfWidth=8e-6; c.surface.uniformityTol=.10;
c.surface.maxInterval=1e-6; % screening heuristic, not universal regime boundary
c.surface.assumeCapillaryRegime=false;
c.surface.dataOrigin='unresolved';
c.surface.maxSlope=.10; % provisional small-amplitude screen
c.pinn.iterations=5000; c.pinn.seeds=[11 22 33]; c.pinn.learnRate=1e-3;
c.pinn.batchF=256; c.pinn.batchE=128; c.pinn.batchB=120;
c.pinn.batchI=128; c.pinn.Tscale=2000;
c.pinn.weights=[1 1 10 10]; % energy, boundary, initial, FEM
c.pinn.validationEvery=100; c.pinn.validationPoints=2000;
c.opt.Pavg=[4 5 6]; c.opt.speed=[.8 1 1.2];
c.opt.radius=[20 22 24]*1e-6;
c.opt.Smin=1e-6; c.opt.Smax=2e-6;
c.opt.Tlim=NaN; c.opt.dmin=NaN; c.opt.dmax=NaN;
c.opt.limitsSource='UNRESOLVED'; c.opt.boundsSource='UNRESOLVED';
if strcmpi(profile,'diagnostic')
    c.scan.nPasses=1; c.scan.xStart=100e-6; c.scan.xEnd=140e-6;
    c.scan.finalCool=20e-6;
elseif ~strcmpi(profile,'baseline')
    error('Use diagnostic or baseline.');
end
end
