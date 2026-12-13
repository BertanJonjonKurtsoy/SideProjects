# Simulation results (PNG)

This folder is the destination for **the original MATLAB-generated figures** from `Kurtsoys_2d_laser_fdtd_v2.m`.

Expected PNG filenames after running the script:

- `Optical_Coarse.png` — flat vs. Gaussian-indented optical response, coarse lateral grid.
- `Optical_Refined.png` — refined-grid optical response and flank FFT.
- `Carrier_Density.png` — normalized free-electron density at the selected sample time.
- `Deposited_Energy.png` — spatial energy-deposition comparisons.
- `Thermal_Surface.png` — temperature and modeled post-pulse surface profiles.

**Upload status:** The actual PNG files have **not yet been committed**. This directory currently provides the figure index and upload destination; an extracted plot in a PDF is not the same thing as a native MATLAB export.

## Add the original results

1. Run `matlab/Kurtsoys_2d_laser_fdtd_v2.m` in MATLAB.
2. Open its generated `matlab/Results_V2/` folder.
3. Copy those five PNGs into **this** GitHub `results/` folder (use **Add file → Upload files** in the GitHub folder).

The code also generates CSV, JSON, and MATLAB data files. These are optional for browsing figures; they can be added separately for reproducibility.

Back to the [project overview](../README.md).
