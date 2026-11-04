# Physics-Informed Neural Networks for PDMS Laser Ablation

MATLAB research portfolio | Crank–Nicolson FDTD | physics-informed learning | inverse-problem identifiability.

This project studies laser heating of PDMS and evaluates what neural networks can—and cannot—learn from numerical temperature fields and nine experimental ablation-depth conditions.

![Four-coefficient validation](figures/four_coefficient_recovery.svg)

## Main results

| Experiment | Result | Evaluation type |
|---|---|---|
| Thermal diffusivity recovery | 1.186% relative error | Synthetic FDTD temperature validation |
| Four coupled residual amplitudes | Maximum relative error **0.007%** | Synthetic, observation-assisted validation |
| Held-out temperature error, four-coefficient PINN | **0.971 K RMSE** | Synthetic held-out samples |
| Nine-fold neural depth correction | **0.718 µm MAE**, 0.813 µm RMSE | Experimental conditions, leave-one-out |
| Nine-fold ridge correction | **0.655 µm MAE**, 0.780 µm RMSE | Same leave-one-out conditions |
| Reported original FDTD depths | **3.778 µm MAE**, 3.887 µm RMSE | Nine provided experimental measurements |

![Nine-fold prediction errors](figures/loocv_comparison.svg)

## Scientific finding: experimental identifiability

The four-amplitude network successfully recovered known coefficients in synthetic training. **This does not establish identification of four physical PDMS parameters.** An experimental forward-map sensitivity study using an assumed energy-budget and geometric laser-overlap approximation produced a 9×4 sensitivity matrix of numerical rank 3 and **effective rank 1**. The four coefficients therefore could not be uniquely estimated under that model.

![Sensitivity directions](figures/experimental_identifiability.svg)

The ridge baseline also slightly outperformed the neural depth-only correction on the nine cases. Both methods are statistical corrections to reported FDTD depths, **not corrected full-physics ablation simulations**.

## Repository organization

- [`matlab/`](matlab/) — MATLAB scripts for simulation, PINN training, and numerical analysis
- [`results/`](results/) — numerical summaries transcribed from MATLAB Command Window output
- [`figures/`](figures/) — vector figure redrawings of reported summary metrics
- [`docs/TECHNICAL_SUMMARY.md`](docs/TECHNICAL_SUMMARY.md) — methodology and findings
- [`docs/SCIENTIFIC_LIMITATIONS.md`](docs/SCIENTIFIC_LIMITATIONS.md) — modeling and parameter-identification limitations
- [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md) — MATLAB workflow and data provenance

## How to reproduce

Requires MATLAB and Deep Learning Toolbox. In a MATLAB Current Folder containing the scripts, first run:

```matlab
prepare_experiment_data
FDTD_export_for_PINN
PINN_validate_on_FDTD
```

Then run `PINN_convergence_study_fixed`, `Step19_coupled_PINN_residual_validation`, `Step21_refine_coupled_PINN_FIXED`, `TaskA_four_coefficient_coupled_PINN`, `TaskB1_experimental_forward_identifiability`, and `TaskC_neural_depth_LOOCV` as needed.

**Data availability:** Original experiments consist of nine reported depth measurements transcribed into the MATLAB preparation script. The temperature data are generated synthetically by the FDTD export script; they are not measured temperatures. The raw `.mat` outputs, full Word/PDF report, and original MATLAB PNGs are not included in this GitHub text-code publication. See [reproducibility notes](docs/REPRODUCIBILITY.md) for exact details.

The scripts and figures were developed and verified in MATLAB during the project, but this GitHub snapshot has not been independently rerun in a new environment.
