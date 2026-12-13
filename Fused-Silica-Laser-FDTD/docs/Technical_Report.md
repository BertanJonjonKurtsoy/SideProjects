# Technical report — Pulsed Laser FDTD and Surface Response in Fused Silica

**Source:** Course report *Modeling Laser–Material Interactions in Fused Silica Using MATLAB* (Rutgers 16:540:573 Advanced Manufacturing Processes, Assignment 2). This Markdown document preserves the reported model description and values; it is not a claim of independent rerunning or experimental verification.

## Model and geometry

The 2D Yee solver updates `E_x`, `E_y`, and `H_z` at an air–silica interface, with split-field absorbing layers. One surface is flat; the other has a **40 nm Gaussian indentation** (lateral standard deviation **160 nm**, approximately 377 nm full width at half maximum). The initial surface is not patterned periodically; the indentation serves as a localized scattering source.

| Parameter | Used value |
|---|---|
| Wavelength | 1064 nm |
| Short simulated pulse | 32 fs Gaussian *field-envelope* FWHM |
| Domain | 15.96 × 5.05 µm, including absorbing layers |
| Lateral resolution comparison | 53.2 nm and 26.6 nm |
| Depth grid spacing | 6.65 nm |
| Refined-grid time step | 0.02023 fs |
| Background high-frequency relative permittivity | 2.2 |
| Drude collision rate | 1.0 × 10¹⁴ s⁻¹ |
| PML width | 0.8 µm |

## Incident-pulse calibration

The provided average power of 1.1 W at 50 kHz corresponds to **22 µJ per pulse**. Assuming the 40 µm spot parameter is a Gaussian 1/e² *fluence radius*, the target on-axis fluence is **0.8754 J/cm²**. The scaled vacuum reference reports **0.8752 J/cm²**, and a backward-to-forward fluence ratio of **0.0125%**.

The 32 fs simulated pulse fits the numerical time window. It **does not reproduce the peak electric field or photoexcitation dynamics of the 5 ns source** from the assignment example; equal fluence does not make those pulse durations physically interchangeable.

## Optical field comparison

For a fixed Drude plasma frequency of `1.5 × 10¹⁶ rad/s`, the study compares time-averaged `|E|²` at the same *local depth* below each surface. The flank analysis omits the central indentation.

| Lateral grid | RMS modulation per flank | Dominant FFT peak |
|---|---:|---:|
| 53.2 nm | 8.94% | 0.955 cycles/µm |
| 26.6 nm | 8.95% | 0.955 cycles/µm |

The RMS difference across these grids is about 0.01 percentage points. Refined-grid crest/trough spacings are reported as about 1.01 and 1.04 µm, suggesting a 1.0–1.1 µm optical modulation scale; however, there are only about two cycles per flank. Only lateral grid spacing was varied here.

## Electron density

The coupled simulation begins without free carriers and uses a rate equation with an eight-photon ionization term, avalanche ionization, and carrier losses. The simulated electron density feeds back into the Drude plasma frequency. The density map is sampled at **120 fs**.

| Quantity | Flat | Indentation |
|---|---:|---:|
| Peak subsurface `N_e/N_cr` during the run | 7.62 | 14.90 |
| Mean `N_e/N_cr` at 53.2 nm local depth and 120 fs | 6.53 | 6.59 |

The flank RMS density modulation relative to the flat case was reported at **5.76%** at 53.2 nm depth; the strongest characteristic spatial scale is about **0.91 µm**. Individual crest spacing varies, so this is *not a demonstrated uniform period*.

The carrier-rate coefficients come from a published model fitted for picosecond/nanosecond pulses and were extrapolated to 32 fs. Thus absolute carrier densities should be treated as **model estimates**, not validated measurements.

## Deposited energy

The carrier calculation tracks both Drude collision losses and photoionization losses through the end of the **175 fs** optical run.

| Quantity | Flat | Indentation |
|---|---:|---:|
| Mean energy per area in the 13.3–99.8 nm layer | 111.5 J/m² | 113.5 J/m² |
| Photoionization share of tracked energy | 47.2% | 46.5% |

At 53.2 nm local depth, flank modulation is about **6.08% RMS** for the indentation. The carrier and energy spectra have a peak near **1.10 cycles/µm** (~0.91 µm). The lateral mean deposited energy for the shallow layer increased about **1.8%**.

## Heating and surface-removal screen

Deposited-energy maps feed a constant-property heat-diffusion calculation over **1 ns**. Two heating scenarios are kept separate:

- **Collisions only:** deposit collision-loss energy as lattice heat.
- **All tracked energy:** assume collision and ionization energy thermalize immediately.

| Peak temperature | Collision heating | All tracked energy as heat |
|---|---:|---:|
| Flat | 863 K | 1,281 K |
| Indentation | 2,158 K | 2,694 K |

Neither case reached the lowest tested temperature threshold of **2,800 K**. The model reported **0 nm** evaporation-driven removal after a single pulse in both geometries. It excludes densification, viscous flow, nonthermal damage, and multipulse structural evolution.

## Code and generated outputs

Run [the MATLAB source](../matlab/Kurtsoys_2d_laser_fdtd_v2.m). It writes `Results_V2/` beside the script, including graphs and diagnostic data:

- `Optical_Coarse.png`, `Optical_Refined.png`
- `Carrier_Density.png`, `Deposited_Energy.png`
- `Thermal_Surface.png`
- `Calibration.json`, `Grid_Comparison.json`, `Carrier_Density.json`, `Deposited_Energy.json`, `Thermal_Surface.json`
- Corresponding profile CSVs and MATLAB data files

These outputs are **generated by running the script** and are not committed as part of the initial code/documentation upload.

## References from the course report

1. A. Rudenko et al., “Spontaneous periodic ordering on the surface and in the bulk of dielectrics irradiated by ultrafast laser,” *Scientific Reports* **7**, 12306 (2017). https://doi.org/10.1038/s41598-017-12502-4
2. Smith et al., *Proceedings of SPIE* **6873**, 68730U (2008). https://doi.org/10.1117/12.774620
3. “Intensity Modulation Effects on Ultrafast Laser Ablation Efficiency and Defect Formation in Fused Silica” (2025) — referenced in the submitted report.
4. Elhadj et al., “Evaporation kinetics of laser heated silica” (2012) — referenced in the submitted report.
5. “Analytical model for CO2 laser ablation of fused quartz” (2015) — referenced in the submitted report.
