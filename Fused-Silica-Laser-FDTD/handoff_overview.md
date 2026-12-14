# HANDOFF — Project Overview (Light Explanation)
## Modeling Laser–Material Interactions in Fused Silica Using MATLAB

**Project owner:** Bertan Kurtsoy  
**Context:** Rutgers 16:540:573 Advanced Manufacturing Processes, Assignment 2, 2026  
**Primary program:** [Kurtsoys_2d_laser_fdtd_v2.m](matlab/Kurtsoys_2d_laser_fdtd_v2.m)  
**Full technical explanation:** [handoff_technical.md](handoff_technical.md)

> This file is written for a new reader or AI collaborator. It explains Bertan's computational project at a high level and distinguishes numerical model predictions from experimental findings.

## 1. The project in plain language

Bertan studied what happens when a pulsed laser interacts with fused silica (glass), focusing on the effect of a tiny surface defect. He compared two situations under the same modeled laser conditions: an **ideal flat surface** and a surface with **one Gaussian-shaped indentation**. The indentation was 40 nm deep at its center, with a lateral Gaussian standard deviation of 160 nm.

The goal was to investigate whether the defect changes where light concentrates, where free electrons appear within the material, and where the material absorbs energy. Bertan then used the predicted energy deposition to estimate temperature and potential surface recession after one pulse.

The assignment also concerned laser-induced periodic surface structures (LIPSS). The project explores related electromagnetic and electron-density modulations, but does **not** experimentally validate permanent LIPSS formation.

## 2. How Bertan approached the problem

Bertan started from the professor's MATLAB FDTD examples and built a more detailed two-dimensional numerical workflow.

| Stage | What Bertan implemented | Why |
| --- | --- | --- |
| **1 — Define the system** | Laser and material parameters, numerical grids, and flat versus indented interfaces. | Keep the comparison controlled. |
| **2 — Calibrate laser excitation** | Calculated pulse energy and inferred target fluence, then scaled a short simulated laser pulse. | Give the optical input a specified energy per area. |
| **3 — Optical scattering** | Ran Maxwell's equations for flat and indented surfaces using a fixed Drude material response; compared coarse versus refined horizontal grid spacing. | Look for changes in the electromagnetic field caused by the defect, not just the beam envelope. |
| **4 — Free electrons and energy** | Coupled the electromagnetic solver to electron generation, avalanche growth, trapping, and energy-loss terms. | Estimate where the laser excites electrons and deposits energy. |
| **5 — Heating and possible removal** | Fed energy-deposition maps into a simplified thermal-diffusion and evaporation-threshold screen. | Estimate temperature and whether one pulse could cause surface recession under the selected assumptions. |

The computational calculations happen inside functions such as **opticalMarch()**, **coupledMarch()**, and **thermalSurface()**. A separate function, **saveComparison()**, examines the computed arrays, creates plots, calculates differences and FFT spectra, and exports reporting files. Plotting is **not** a second physics simulation.

## 3. Important settings and how to interpret them

- The laser wavelength was **1064 nm**.
- The reference assignment used **1.1 W average power** and **50 kHz repetition rate**, equivalent to **22 µJ per pulse**.
- Treating the stated **40 µm spot** as the Gaussian 1/e² fluence radius gives about **0.875 J/cm²** on-axis target fluence.
- The MATLAB run used a much shorter **32 fs Gaussian field-envelope pulse** centered at 65 fs within about **175 fs** of optical simulation time.
- The surface defect was **40 nm** deep, Gaussian width parameter **160 nm**.
- The horizontal grid comparison was **53.2 nm versus 26.6 nm** spacing; the vertical spacing was about **6.65 nm**.
- The code used **0.8 µm absorbing boundary layers (PML)**.
- The electron density was sampled at roughly **120 fs**.

**Important:** The 32 fs pulse was scaled to have the same inferred incident **fluence** as the reference. That does **not** mean it has the same pulse duration, peak field/intensity, or electron-excitation response as the professor's 5 ns example.

## 4. What the results represent

### Optical response

The solver calculates an electric-field intensity map. Bertan compared the flat and defected surfaces at the **same depth measured from each local surface**, then measured percentage changes on the **left and right flanks** (regions on either side of the indentation). An FFT was used to look for repeated spatial variations.

### Carrier density

The output **Carrier_Density** reports predicted free-electron density relative to a critical density, **Ne/Ncr**. Here, *carrier* means an electron in the material, **not** the laser itself.

### Deposited energy

**Deposited_Energy** represents modeled energy transferred to the material (J/m³). The code distinguishes energy associated with electron collisions from the energy-loss channel attributed to photoionization. **Carrier density and deposited energy are not added together**; they describe different quantities.

### Thermal and surface response

The model starts from deposited energy, estimates heating, and allows energy to diffuse through the material. Bertan evaluated two cases: (1) only the collision-loss energy becomes heat, and (2) all tracked collision-plus-ionization energy becomes heat immediately. These two answers are reported **separately** as a sensitivity comparison.

## 5. Main numerical results Bertan reported

These values come from Bertan's submitted course report; the handoff does not independently rerun MATLAB.

| Quantity | Flat surface | Indented surface |
| --- | ---: | ---: |
| Peak reported normalized electron density, Ne/Ncr | 7.62 | 14.90 |
| Mean Ne/Ncr at 53.2 nm local depth and 120 fs | 6.53 | 6.59 |
| Mean deposited energy in 13.3–99.8 nm layer | 111.5 J/m² | 113.5 J/m² |
| Peak temperature: collision-energy heating | 863 K | 2,158 K |
| Peak temperature: all tracked energy as heat | 1,281 K | 2,694 K |
| Estimated evaporation-driven removal, one pulse | 0 nm | 0 nm |

The fixed-Drude optical test showed about **8.94–8.95% RMS flank modulation** on the two horizontal grid resolutions, with a dominant FFT frequency near **0.955 cycles/µm**. Because only about two full oscillations appeared on each flank, the associated spacing is an **exploratory characteristic scale**, not proof of uniform or permanent LIPSS.

In the thermal stage, neither heating assumption reached the lowest tested evaporation criterion (**2800 K**); hence, the model predicted **zero surface recession** for the single pulse.

## 6. What Bertan did *not* establish

**Experimental accuracy:** No direct measured-versus-predicted validation of electron density or ablation depth was performed here.

**Full ripple formation:** A periodic optical or carrier-density signal is not the same as physical grooves in glass. The code lacks multipulse geometry evolution, viscous flow, densification, and nonthermal damage physics.

**True 3D electromagnetics:** The governing FDTD model has two physical space dimensions. Optional 3D-looking plots do not change that.

**A full convergence study:** Bertan compared horizontal grid spacing in the optical model, but the document does not show convergence over every spatial, temporal, and physical-model parameter.

**Validated ultrashort-pulse coefficients:** The carrier rate coefficients were taken from a longer-pulse source and used for a 32 fs pulse as an exploratory extrapolation.

## 7. Repository map and reproduction

| Path | Content |
| --- | --- |
| [matlab/Kurtsoys_2d_laser_fdtd_v2.m](matlab/Kurtsoys_2d_laser_fdtd_v2.m) | Main MATLAB simulation, analysis, figures, and export functions. |
| [docs/Technical_Report.md](docs/Technical_Report.md) | Detailed numerical values and discussion. |
| [results/](results/) | Four existing **report-extracted PNGs**, not the original complete MATLAB-generated output set. |
| [handoff_technical.md](handoff_technical.md) | Equations, function details, calculations, limitations, and development guidance. |

To reproduce the project, open the **v2 MATLAB file** and run it. The script performs calibration, two optical-grid comparisons, two coupled carrier runs, and thermal screening, then writes graphs and data to **Results_V2/** beside the MATLAB script. The original generated Results_V2 data directory is not fully checked into GitHub.

## 8. Short explanation of Bertan's work

**Bertan developed a 2D MATLAB FDTD workflow to study how a small Gaussian indentation changes pulsed-laser interactions with fused silica.** He first modeled electromagnetic scattering, then connected the optical solution to electron generation and energy deposition, and finally estimated temperature and single-pulse surface recession under two heating assumptions. He compared flat versus indented surfaces and two lateral mesh resolutions, reported exploratory interference-related spatial patterns, and identified that the model predicted **no evaporation-driven removal** under the chosen conditions.

## 9. Instructions for a future collaborator or AI

Read this handoff, then the [full technical handoff](handoff_technical.md), the [source code](matlab/Kurtsoys_2d_laser_fdtd_v2.m), and the [technical report](docs/Technical_Report.md). Preserve the distinction between **computed output**, **reported result**, and **experimentally confirmed physics**. Do not invent new MATLAB runs, experimental agreement, full 3D solutions, validated LIPSS, or surface-removal mechanisms that are not in the code.

---
*Written from the v2 MATLAB source and submitted Assignment 2 report; no new MATLAB computation was performed to prepare this handoff.*
