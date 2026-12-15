# Reproducibility and scientific limitations

This file documents the evidence levels reported in Bertan's Fall 2026 project, **not independent experimental confirmation**.

## Verified vs. unresolved

- The final report records **10 numerical verification checks passed**, including benchmarks for conduction and a pulse-averaged moving Gaussian source.
- The baseline **3D thermal model is not fully mesh converged**. The last tested 10 to 7.5 µm lateral refinement changes melt time by approximately 10% and remelt depth by approximately 19%, above the chosen 2% threshold.
- A number of physical/process values are estimates: absorptivity 0.35, emissivity 0.35, laser intensity convention, specimen geometry, and fixturing.
- Experimental measurements of the same surfaces and polished outputs **were not available**. Thus neither predicted melt depths nor final Sa have been externally validated.
- The smaller 2 µm test patch was useful for code testing but not for polishing-performance claims.
- Starting surfaces were synthetic or spark-eroded measured maps, **not actual LPBF implant height maps**.
- For stronger cases, the absence of evaporation/recoil and melt flow becomes material, especially the 20.1 W case whose predicted temperature exceeds the material boiling point.
- The physics-informed neural network, Gaussian-process correction, and constrained optimization **were developed as prospective tools but were not run**.
- An inferred Sa target of 1–2 µm is provisional and does not prove biological performance.

## Two distinct computational workflows

1. `2_matlab_original_model`: three consolidated MATLAB files for 3D enthalpy FEM; use `START_HERE.m` for verification/diagnostic, then the baseline. Some of the verification notes were prepared in Python/Octave prior to local MATLAB runs.
2. `3_matlab_realistic_surface`: separate MATLAB surface and pulse-averaged models; `realistic_surface_analysis('verify')`, then `'thermal'`, `'surface_synthetic'`, `'measured'`, `'figures'`. The measured-map workflow needs Image Processing Toolbox and three CSV datasets.

When presenting this work, quote the **actual reported model numbers**, with their assumptions, rather than claiming a validated Ti-6Al-4V laser polishing recipe. The submitted report and presentation are the canonical source of the final results.
