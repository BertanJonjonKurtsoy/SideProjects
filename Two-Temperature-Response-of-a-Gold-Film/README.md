# Two-Temperature Response of a Gold Film

How long does it take a 50 nm gold film to redistribute the energy from a 200 fs laser pulse? In this MATLAB simulation, the electrons at the illuminated surface reach **3,340 K at 0.536 ps**. The rear electron peak follows **156 fs later**. By **35.36 ps**, the electron and lattice temperatures differ by less than 1 K at every simulated depth and stay within that range through 40 ps.

[MATLAB script](matlab/Assignment3_Au_TTM.m) · [Results and data](results/) · [Project report (PDF)](docs/Two-Temperature-Response-of-a-Gold-Film.pdf)

![The front and rear electron temperatures spike during the first picosecond. Both approach the more slowly rising lattice temperature over 40 ps.](results/temperature_transients.png)

## What the simulation predicts

The laser deposits energy in the electrons. Electron conduction spreads that energy through the film, while electron–phonon coupling transfers it to the lattice. The first 2 ps show why the front and rear peaks occur at different times.

![The front electron temperature peaks at 0.536 ps and the rear at 0.692 ps. The lattice heats more slowly.](results/early_time.png)

| Quantity | Illuminated surface | Rear surface |
|---|---:|---:|
| Peak electron temperature | 3,339.52 K | 3,196.89 K |
| Time of electron peak | 0.536 ps | 0.692 ps |
| Electron temperature at 40 ps | 1,553.44 K | 1,553.41 K |
| Lattice temperature at 40 ps | 1,553.94 K | 1,552.78 K |

## Run in MATLAB

Open [Assignment3_Au_TTM.m](matlab/Assignment3_Au_TTM.m) and select **Run**, or run the following command from the project folder in MATLAB.

```matlab
run(fullfile('matlab', 'Assignment3_Au_TTM.m'))
```

The script uses base MATLAB with `ode15s`, `tiledlayout`, and `exportgraphics`. It includes its own functions and needs no input files or additional toolboxes. Running it regenerates the plots, data, and convergence checks in [results/](results/) and overwrites files with the same names. The physical parameters and solver settings are at the top of the script.

## Model and numerical checks

Both surfaces are insulated and the film starts at 300 K. The model treats 400 J/m² as incident fluence. With 95% reflectivity and a 15.3 nm optical absorption depth, the exponential source deposits **19.2383 J/m²** inside the film.

The solver uses conservative finite differences across 51 depth nodes and adaptive time integration with MATLAB's `ode15s`. It averages the conductivity at each interior face and integrates the source over each node's volume. The grid check increases the node count to 101. The separate time check tightens both tolerances tenfold and halves the maximum time steps.

| Numerical check | Largest difference |
|---|---:|
| Grid refinement from 1 to 0.5 nm | 0.07116 K |
| Tighter time integration | 0.00154 K |
| Energy residual relative to final deposited energy | 0.000112% |

The temperature differences above are maxima over all four surface histories. The energy check compares the integrated laser input with the change in electron and lattice energy.

![Depth versus time maps for electron and lattice temperatures, with separate color scales.](results/temperature_fields.png)

The prescribed cubic lattice heat capacity limits the physical interpretation of the temperatures. The model omits latent heat, phase changes, stress, and material removal. The numerical checks establish consistency of the calculation. Experimental validation and a phase-change model would be needed to assess melting or ablation depth.

## Background

This project was part of Advanced Manufacturing Processes at Rutgers University. [Ivanov and Zhigilei (2003)](https://doi.org/10.1103/PhysRevB.68.064114) describe the coupled electron and lattice physics. Their gold simulations use uniform deposition and an atomistic lattice model. This project uses an exponential source and a continuum model for both temperatures.
