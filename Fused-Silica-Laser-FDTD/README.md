# Modeling Laser–Material Interactions in Fused Silica Using MATLAB

**Rutgers University · 16:540:573 Advanced Manufacturing Processes · Assignment 2 (2026)**

A **2D finite-difference time-domain (FDTD)** simulation of pulsed-laser interaction with fused silica, comparing a flat interface against a **single Gaussian indentation**. The project connects optical scattering, free-carrier generation, optical energy deposition, and a simplified post-pulse thermal/surface-response model.

> **Scope:** This is a research/teaching simulation, not an experimentally validated ablation or LIPSS predictor. The incident pulse was shortened from the assignment example (5 ns) to 32 fs while matching an inferred fluence, which does not preserve peak intensity or ionization dynamics.

## Files

- [MATLAB source code](matlab/Kurtsoys_2d_laser_fdtd_v2.m) — complete simulation, including locally defined functions.
- [Technical report and reported results](docs/Technical_Report.md) — parameters, numerical comparisons, limitations, and references.
- [Results (PNG figures)](results/) — four report-extracted simulation figure PNGs, with previews.
- [Handoff — overview](handoff_overview.md) — light explanation of what Bertan did and why.
- [Handoff — technical](handoff_technical.md) — complete equations, algorithms, parameters, outputs, and limitations.

The script writes its computed outputs to a **`Results_V2/`** directory beside the `.m` file. The GitHub [results/](results/) directory contains four cropped figures from the uploaded course report; **the original MATLAB-generated `Results_V2/` data files have not been uploaded**. Run the script locally to reproduce them.

## Modeling workflow

1. **Set up the problem.** Specify a 1064 nm laser and air–silica geometry: either a flat surface or a 40 nm-deep Gaussian indentation with lateral standard deviation 160 nm.
2. **Calibrate the incident pulse.** Use the assignment's 1.1 W, 50 kHz, and assumed 40 µm Gaussian spot radius to infer 22 µJ per pulse and about **0.875 J/cm²** on-axis fluence. Scale a 32 fs simulated pulse to that fluence.
3. **Isolate optical scattering.** Solve the 2D Yee-grid Maxwell equations with a fixed Drude response for both surfaces, compare equal-depth `|E|²`, examine flank modulation and spatial FFTs, and test coarse versus refined lateral grid spacing.
4. **Couple free-carrier dynamics.** Evolve photoionization, avalanche growth, trapping, and a density-dependent Drude response. Compare **`N_e/N_cr`** at 120 fs and distinguish collision versus ionization contributions to deposited energy.
5. **Estimate thermal response.** Convert deposited energy to temperature using simplified fused-silica properties; test collision-only heating versus instant thermalization of all tracked energy, diffuse for 1 ns, and screen for possible evaporation-driven surface recession.
6. **Report and export.** Save PNG plots, CSV profiles, JSON metrics, and MATLAB `.mat` data.

## Selected results reported in the course report

| Metric | Flat interface | Gaussian indentation |
|---|---:|---:|
| Peak normalized carrier density, `N_e/N_cr` | 7.62 | 14.90 |
| Mean `N_e/N_cr` at 53.2 nm local depth, 120 fs | 6.53 | 6.59 |
| Mean deposited energy in the 13.3–99.8 nm layer | 111.5 J/m² | 113.5 J/m² |
| Peak temperature, collision-energy heating | 863 K | 2,158 K |
| Peak temperature, all tracked energy as heat | 1,281 K | 2,694 K |
| Estimated single-pulse evaporation recession | 0 nm | 0 nm |

The fixed-Drude optical comparison reported an approximately **0.955 cycles/µm** dominant flank frequency on both lateral grids (53.2 and 26.6 nm). Only about two cycles appeared per flank: treat the inferred scale as *exploratory*, not a confirmed uniform LIPSS period.

## Running the model

1. Open `matlab/Kurtsoys_2d_laser_fdtd_v2.m` in MATLAB (the script uses functions defined at the end of the same file).
2. Run the script. It executes the calibration, coarse/refined optical comparisons, coupled carrier-energy calculations, and thermal screening in sequence.
3. Examine `matlab/Results_V2/` for `Optical_Coarse.png`, `Optical_Refined.png`, `Carrier_Density.png`, `Deposited_Energy.png`, `Thermal_Surface.png`, diagnostic JSON/CSV, and `.mat` files.

**Dependencies:** MATLAB with support for `exportgraphics`, `tiledlayout`, and the `figure('Theme','light')` property (R2025a or newer for the last property). No execution was performed by the GitHub uploader.

## Limitations

- The 2D model represents an idealized *cross-section*. The localized 2D indentation is not a true 3D isolated pit.
- The simulated carrier-generation parameters are extrapolated from literature calibrated for longer pulses; absolute carrier densities require validation.
- The thermal approximation uses constant properties and threshold-based recession. It omits melt flow, densification, nonthermal damage, and multipulse feedback.
- The results show predicted optical/carrier modulations, **not experimentally verified permanent LIPSS**.

See [the technical report](docs/Technical_Report.md) for details and references.
