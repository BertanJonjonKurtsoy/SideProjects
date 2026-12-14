# Simulation results

These files come from the 50 nm Au film simulation with a 200 fs pulse and 400 J/m² incident fluence. Run the [MATLAB script](../matlab/Assignment3_Au_TTM.m) to regenerate them.

| File | Contents |
|---|---|
| [temperature_transients.png](temperature_transients.png) | Front and rear electron and lattice temperatures over 40 ps |
| [early_time.png](early_time.png) | The first 2 ps, including both electron peaks |
| [temperature_fields.png](temperature_fields.png) | Electron and lattice temperatures through the full film thickness |
| [temperature_transients.fig](temperature_transients.fig) | Editable MATLAB figure of the 40 ps transient |
| [temperature_history.csv](temperature_history.csv) | 2,901 samples with time in ps, four surface temperatures in K, and input and stored energy in J/m² |
| [convergence.csv](convergence.csv) | Largest change in each temperature history under grid and time refinement, in K |
| [Assignment3_Au_TTM_results.mat](Assignment3_Au_TTM_results.mat) | Full temperature fields, simulation parameters, energy histories, and numerical diagnostics |

The original MATLAB run supplied the MAT, FIG, and CSV files. The PNGs preserve the decoded pixels of the shared WebP exports. MATLAB writes PNGs directly when you rerun the simulation.

## Inspect the saved fields

From the project folder in MATLAB, load the results and find the maximum electron–lattice temperature difference across all 51 depth nodes at the last time sample.

```matlab
data = load(fullfile('results', 'Assignment3_Au_TTM_results.mat'));
maxGap_K = max(abs(data.Te(end,:) - data.Tl(end,:)))
```

The saved run gives approximately **0.6303 K**. Rows of `Te` and `Tl` correspond to `t_ps` in picoseconds. Columns correspond to `z` in meters, from the illuminated surface to the rear.

![Front and rear electron and lattice temperature histories](temperature_transients.png)
![Surface temperature histories for the first 2 ps](early_time.png)
![Temperature fields through the film](temperature_fields.png)
