# Thermal Modeling and Numerical Verification of Pulsed Laser Polishing of AM Ti-6Al-4V

**Author:** Bertan Jonjon C. Kurtsoy  
**Course:** Advanced Manufacturing Processes — Rutgers University, Fall 2026  
**Focus:** MATLAB thermal FEM, laser polishing, capillary surface smoothing, numerical verification, roughness metrology.

## Project report and presentation

- **[Final technical report (PDF)](docs/Ti64_laser_polishing_report_final.pdf)**
- **[Final project presentation (PowerPoint)](docs/Ti64_Laser_Polishing_Presentation_v4.pptx)**

## Project objective

Bertan investigated whether pulsed laser polishing could improve the surface finish of additively manufactured Ti-6Al-4V and approach a provisional areal surface roughness target of **Sa = 1–2 µm**. Rather than assuming that melting guarantees a smooth surface, he combined a thermal model with an explicit surface-response calculation and tested the effect of starting topography, processing conditions, and roughness filtering.

**Outcome:** The target was **not achieved** by the proposed parameters within three modeled passes, and the thermal mesh was **not fully converged**. The work is a computational study, **not experimentally validated process optimization**.

## Methods

1. **Transient thermal FEM:** Bertan modeled a 240 × 120 × 60 µm Ti-6Al-4V coupon using an enthalpy formulation with temperature-dependent material properties and latent heat. A moving Gaussian surface flux represents a pulsed laser.
2. **Numerical checks:** The code tests source-energy integration, conduction, energy balance, solver behavior, and selected analytic benchmarks. The last mesh refinement did not meet the project's own 2% criterion for remelt depth and melt duration.
3. **Surface predictions:** Predicted melt duration and depth drive a capillary-wavelength attenuation model. Bertan examined synthetic wire-cut and LPBF-like surfaces, then three publicly available spark-eroded Ti-6Al-4V height maps. These are **stand-ins**, not measured LPBF implant surfaces.
4. **Sensitivity analyses:** He evaluated 5 W, 10 W, and 20.1 W interpretations with differing scan speeds, plus unfiltered and filtered areal roughness.
5. **Proposed future work:** A physics-informed neural surrogate, discrepancy correction, and constrained optimization were designed in code but **not trained or executed**.

## Key reported results

| Case / test | Result |
|---|---|
| 5 W average, 500 kHz, 220 ns, 1 m/s, 3 passes | Maximum temperature **2,441 K**; maximum melt depth **0.945 µm** |
| 5 W, three passes, synthetic wire-cut stand-in | Unfiltered Sa **5.21 → 5.02 µm** |
| 5 W, three passes, synthetic LPBF stand-in | Unfiltered Sa **7.22 → 6.67 µm** |
| 10 W, 0.2 m/s, pulse-averaged thermal case | Melt depth **13.3 µm** |
| 20.1 W, 0.2 m/s, pulse-averaged thermal case | Melt depth **28.0 µm**; predicted **4,254 K** exceeds boiling, so the model's no-evaporation assumption is a serious limitation |
| 20.1 W, three passes, three measured spark-eroded maps rescaled to 5.226 µm | Unfiltered final Sa **2.93–3.14 µm** |
| 10 → 7.5 µm lateral mesh change | Peak-temperature change **0.6%**, melt-time change **10%**, melt-depth change **19%** |
| Verification suite | **10/10** reported tests passed; this does not establish experimental predictive accuracy |

These findings are from the final report. Material absorptivity (0.35), beam radius (22 µm), and several process inputs were assumptions. See the report for all caveats and definitions.

## Project materials

**Source provided with this project:** two separate MATLAB workflows, numerical result files, a 23-page technical report, and a final presentation. **GitHub contains the final technical report, presentation, documentation, and two small MATLAB entry/configuration files; the full code/results archive is distributed separately.**

- **Original thermal FEM workflow:** `2_matlab_original_model/` contains `START_HERE.m`, `project_config.m`, and `run_project.m`.
- **Realistic surface workflow:** `3_matlab_realistic_surface/` contains `realistic_surface_analysis.m`, `realistic_surface_config.m`, three measured-map CSV inputs, comparison CSVs, and reproducibility notes.
- **Figures / data:** `4_results_and_figures/` includes thermal trajectories, melt cross sections, surface maps, and roughness comparisons.
- **Technical documents:** [Final report](docs/Ti64_laser_polishing_report_final.pdf) and [final presentation](docs/Ti64_Laser_Polishing_Presentation_v4.pptx).

> **Repository upload status:** The narrative and documentation are published here. The two large main MATLAB solvers, original PNGs, and measured height-map CSVs have not yet been uploaded to this GitHub directory. The provided project ZIP in the assignment conversation contains the code/results. The entry point in `matlab/` will not run until `run_project.m` is added.

## Suggested figures

- **Pulse-by-pulse thermal response:** see slide 22 of the supplied presentation
- Thermal cross-section at the peak (report slide 23)
- Melt-depth comparison for 5 W, 10 W, and 20.1 W (report slide 24)
- Measured-map roughness under multiple passes (report slides 28–29)

## Interpret the findings carefully

- **Numerical verification** checks implementation; it cannot substitute for thermal or roughness measurements.
- The small 2 × 2 µm original patch gave artificially near-zero roughness, which Bertan identified as a **patch-size artifact**.
- Filtering with a 0.25 mm cutoff removes considerable longer-wavelength structure. Filtered Sa values must not be compared as though the laser alone removed that waviness.
- The peak-power ambiguity in Ma et al. (2017), uncertain absorptivity, lack of experimental validation, and incomplete mesh convergence limit any proposed operating recipe.
- No biological integration, actual implant performance, full thermo-fluid melt flow, evaporation, or recoil pressure was simulated.

## References and provenance

The study reviews Yang et al. (2020), Ma et al. (2017), Perry et al. (2009), Kaynak and Kitay (2018), Wennerberg and Albrektsson (2009), Vadali et al. (2012), Raissi et al. (2019), and Zhu et al. (2021), with surface-data context from Solheid et al. (2022) and Moreira et al. (2024). Refer to the final technical report for the complete bibliography.

**Author:** Bertan Jonjon C. Kurtsoy
