# SideProjects

A portfolio of **physics-based modeling, laser-material interactions, scientific computing, and applied engineering** projects by **Bertan Kurtsoy**. Projects include runnable MATLAB code, numerical results, and technical reports where available.

## Research and computational manufacturing

| Project | Methods | Explore |
|---|---|---|
| **Laser Polishing of Additively Manufactured Ti-6Al-4V** | Transient 3D enthalpy FEM, pulsed Gaussian heating, capillary surface smoothing, roughness analysis, verification | [Overview](Ti64-Laser-Polishing/) · [Report](Ti64-Laser-Polishing/docs/Ti64_laser_polishing_report_final.pdf) · [Presentation](Ti64-Laser-Polishing/docs/Ti64_Laser_Polishing_Presentation_v4.pptx) |
| **Two-Temperature Response of a Gold Film** | Coupled electron–lattice PDEs, conservative finite differences, stiff MATLAB integration, convergence and energy checks | [Code, report, results](Two-Temperature-Response-of-a-Gold-Film/) |
| **Fused-Silica Laser FDTD** | 2D Yee-grid electromagnetic solver, carrier generation, Drude response, optical deposition, thermal calculations | [Code and results](Fused-Silica-Laser-FDTD/) |
| **Physics-Informed Neural Modeling of PDMS Laser Ablation** | Heat-transfer simulation, physics-informed neural networks, coefficient identification, experimental-depth estimation | [Research project](PDMS-Laser-Ablation-PINN/) |

### Laser polishing of additively manufactured Ti-6Al-4V

**[Project report (PDF)](Ti64-Laser-Polishing/docs/Ti64_laser_polishing_report_final.pdf) · [Project presentation (PowerPoint)](Ti64-Laser-Polishing/docs/Ti64_Laser_Polishing_Presentation_v4.pptx)**

Bertan investigated whether pulsed-laser remelting and modeled surface relaxation could bring rough Ti-6Al-4V surfaces toward a provisional **Sa = 1–2 µm** target. He combined a 3D MATLAB enthalpy-based finite-element model with surface-spectrum analysis of synthetic and publicly available measured height maps. **The proposed 5 W process did not meet the target**; thermal-grid convergence and experimental validation remain limitations. [Methods, findings, and project files →](Ti64-Laser-Polishing/)

### Two-temperature response of a gold film
Bertan simulated a **200 fs pulse** on a **50 nm gold film**, solving nonlinear coupled electron and lattice energy equations. The model predicted a **3,339.52 K** peak front electron temperature and approximate **1,553 K** long-time equilibrium, with mesh/time refinement and energy conservation diagnostics. [View the MATLAB model →](Two-Temperature-Response-of-a-Gold-Film/)

### Pulsed laser response of fused silica
A 2D finite-difference time-domain study of a flat interface versus a Gaussian indentation, including electromagnetic field interference, photoionization/Drude coupling, energy deposition, and a single-pulse surface-removal screen. [Explore FDTD source and results →](Fused-Silica-Laser-FDTD/)

### Physics-informed modeling of PDMS laser ablation
Heat-transfer modeling and PINN-based coefficient recovery and discrepancy analysis, including tests against limited experimental depth data and identifiability considerations. [Explore the PINN project →](PDMS-Laser-Ablation-PINN/)

## Industrial engineering and operations research

- **[Rutgers Student Stress Statistical Analysis](Rutgers-Student-Stress-Statistical-Analysis/)** — Survey of 162 students, statistical testing, and regression analysis to examine factors associated with stress. [Presentation](Rutgers-Student-Stress-Statistical-Analysis/Rutgers_Stress_Research_Presentation.pptx)
- **[Pharmacy Queuing Theory Analysis](Pharmacy-Queuing-Theory-Analysis/)** — Compared M/M/1 and M/G/1 models using observed pharmacy pickup-counter data to evaluate waiting times and staffing. [Presentation](Pharmacy-Queuing-Theory-Analysis/QueuingProject_MM1Jits.pptx)

## Other projects

- **[Black–Scholes Side Project — Report (PDF)](BlackScholesSideProjectFinal.pdf)** — Quantitative finance / options-pricing project report.
- **[Laser-Engraved Business Cards — Project Report (PDF)](LaserEngravingBusinessCardsProjectFinal1.pdf)** — Laser fabrication and process-design project.
- **[Trading Days Until Option Expiration — VBA Module (PDF)](2024TradingDaysUntilOptionContractExpirationVBAmodule.pdf)** — VBA work associated with option expiration calendars.

## Reading and reuse

Each project README explains its computational approach, available files, assumptions, key results, and limitations. **Numerical verification is not the same as experimental validation.** The models and results are research/coursework artifacts, not certified manufacturing process recipes.

**Tools:** MATLAB · Python · numerical PDEs · FEM/FDTD · machine learning · surface metrology · process modeling

**Author:** Bertan Kurtsoy · Rutgers University, Industrial & Systems Engineering
