# HANDOFF — Complete Technical Reference
## Modeling Laser–Material Interactions in Fused Silica Using MATLAB

**Project:** Rutgers 16:540:573 Advanced Manufacturing Processes, Assignment 2 (2026)  
**Project owner:** Bertan Kurtsoy  
**Main implementation:** [Kurtsoys_2d_laser_fdtd_v2.m](matlab/Kurtsoys_2d_laser_fdtd_v2.m) (about 800 source lines)  
**Companion for nontechnical readers:** [handoff_overview.md](handoff_overview.md)  
**Recorded numerical outcomes:** [Technical_Report.md](docs/Technical_Report.md) and [results/](results/)

> **Evidence and scope.** This handoff describes what is in Bertan's MATLAB v2 source and what the submitted course report states. It is not an independent re-execution, a complete numerical verification, or an experimental validation. Reported values are explicitly labeled as such. Any future modifications should preserve that distinction.

---

## 1. Scientific objective and questions

Bertan extended a professor-provided 2D pulsed-laser FDTD electromagnetic example into a chain of related numerical models for fused silica. The assignment's broad objective concerned laser-induced electron-plasma patterns beneath the surface and their relationship to LIPSS-like ripple signatures.

The project asks four distinct questions:

1. **Scattering:** Does adding a small, localized surface indentation change the space-dependent electric-field intensity compared with a flat interface?
2. **Electron dynamics:** When a carrier-generation equation is coupled to Maxwell's equations, what spatial distribution of free-electron density does the pulse produce?
3. **Energy transfer:** How much optical energy is assigned to electron-collision loss versus photoionization loss, and how does the defect affect the distribution?
4. **Thermal consequence:** What temperatures and estimated evaporation-related surface recession follow if those energy channels are converted into lattice heat under two alternative assumptions?

**Interpretation boundary:** Electromagnetic interference, transient free-electron modulation, and permanent etched/ablated surface grooves are three different physical objects. Bertan's numerical output represents the first two and a simplified temperature/removal screen. It does not simulate full multipulse morphology evolution.

## 2. Model geometry, coordinates, and discretization

### 2.1 Two geometries

Bertan deliberately compares exactly two interfaces:

- **Flat:** $s_{\mathrm{flat}}(x)=0$.
- **Indented:** $s_{\mathrm{defect}}(x)=d\exp[-x^2/(2\sigma^2)]$, where $d=40\,\mathrm{nm}$ and $\sigma=160\,\mathrm{nm}$.

The code treats **positive vertical displacement as depth into the material**: a positive Gaussian surface coordinate represents an indentation, not a protruding bump into the air. The indentation is centered at $x=0$; its Gaussian FWHM is $2\sqrt{2\ln2}\,\sigma\approx377$ nm.

The numerical geometry is a 2D $x$–$y$ cross-section. A defect in this solver behaves as an infinitely extended ridge/groove-like cross-section in the omitted third spatial direction, **not** a true 3D isolated pit. The comparison remains meaningful for the defined 2D scattering problem.

Material fractions are formed on staggered Yee electric-field control volumes so cells intersected by the interface have partial material occupancy. The functions **opticalMarch()** and **coupledMarch()** compute separate material fractions for the $E_x$ and $E_y$ locations.

### 2.2 Computational domain

**Source parameters (MATLAB struct p):**

| Variable | Code value | Physical/numerical meaning |
| --- | ---: | --- |
| c | 299792458 m/s | Vacuum light speed |
| lambda | 1064e-9 m | Carrier wavelength |
| epsInf | 2.2 | Background relative permittivity |
| gamma | 1e14 s^-1 | Electron momentum-relaxation/collision frequency |
| fixedWp | 1.5e16 rad/s | Fixed-Drude optical-baseline plasma frequency |
| fieldFwhm | 32e-15 s | Gaussian **electric-field amplitude-envelope** FWHM |
| pulseCenter | 65e-15 s | Optical-envelope center |
| endTime | 175e-15 s | Total simulated optical time |
| carrierSampleTime | 120e-15 s | Carrier-density snapshot time |
| sourcePosition | -1.4e-6 m | Source line in the air region |
| beamWidth | 5.5e-6 m | Super-Gaussian line-source width parameter |
| pmlWidth | 0.8e-6 m | Absorbing-layer thickness |
| defectDepth | 40e-9 m | Indentation displacement at center |
| defectSigma | 160e-9 m | Gaussian lateral standard deviation |
| averagePower | 1.1 W | Course-reference average laser power |
| repRate | 50e3 Hz | Course-reference pulse repetition rate |
| waist | 40e-6 m | **Assumed** 1/e² Gaussian fluence radius for calibration |
| profileHalfWidth | 3e-6 m | Central half-width of sampled/compared profiles |
| opticalDepth | 0.15e-6 m | Depth limit for fixed-Drude optical diagnostic |
| thermalDepth | 0.80e-6 m | Depth recorded for coupled carrier/energy model |

**makeGrid(p, pointsPerWavelength)** constructs two meshes:

- **Coarse:** $dx=\lambda/20=53.2$ nm.
- **Fine:** $dx=\lambda/40=26.6$ nm.
- **Both:** $dy=\lambda/160=6.65$ nm.
- **Lateral extent:** approximately $-7.98$ to $+7.98$ µm.
- **Vertical extent:** $y=(-500,\ldots,260)\,dy$, approximately $-3.325$ µm in air to $+1.729$ µm within the material.

In the file's orientation, $y<0$ is air and $y>0$ is bulk fused silica. **makeGrid()** also defines the source row, central region of interest, temporal source waveform, and a check that the chosen defect is resolved by the grid.

For a vacuum 2D Yee update, the CFL-style timestep is:

$$
\Delta t=\frac{0.94}{c\sqrt{(1/\Delta x)^2+(1/\Delta y)^2}}.
$$

The course report quotes a refined-grid timestep near **0.02023 fs**. The script includes additional Drude/coupled-model stability assertions. These inequalities are necessary numerical safeguards but **not** a full stability/convergence proof of the nonlinear system.

**What Bertan actually refined:** Only the **horizontal** mesh spacing in the optical comparison; $dy$ remained fixed. The source amplitudes, time steps, and number of steps depend on the grid. It would be inaccurate to call this a complete 2D space-time convergence study.

## 3. Maxwell solver and absorbing boundaries

### 3.1 Field components and Yee staggering

The simulation uses **TMz fields**:

$$
\mathbf{E}=(E_x,E_y,0),\qquad \mathbf{H}=(0,0,H_z).
$$

Magnetic and electric components are stored at different staggered locations:

- $E_x$ on $(x+\Delta x/2,y)$ nodes.
- $E_y$ on $(x,y+\Delta y/2)$ nodes.
- $H_z$ on $(x+\Delta x/2,y+\Delta y/2)$ cell centers.

The continuum Maxwell curl relations underlying these updates are:

$$
\frac{\partial H_z}{\partial t}
=\frac{1}{\mu_0}\left(\frac{\partial E_x}{\partial y}
-\frac{\partial E_y}{\partial x}\right),
$$

$$
\varepsilon_0\varepsilon_\infty\frac{\partial E_x}{\partial t}
=\frac{\partial H_z}{\partial y}-J_x,
\qquad
\varepsilon_0\varepsilon_\infty\frac{\partial E_y}{\partial t}
=-\frac{\partial H_z}{\partial x}-J_y.
$$

In the implementation, effective local dielectric factors vary with the fraction of an electric-field control interval filled by material. The solver normalizes magnetic field as $h=Z_0H_z$, with $Z_0=\mu_0c$, and uses correspondingly normalized Drude currents. This reduces numerical scaling disparities in the time-marching arrays.

### 3.2 Drude material response

For a prescribed Drude plasma frequency, current density follows

$$
\frac{\partial\mathbf{J}}{\partial t}+\gamma\mathbf{J}
=\varepsilon_0\omega_p^2\mathbf{E}.
$$

Bertan's fixed-Drude optical baseline holds $\omega_p=1.5\times10^{16}$ rad/s throughout the material. The later **coupled** solver replaces that fixed response with an electron-density-dependent Drude drive.

The code uses an exponential current-decay factor $\exp(-\gamma\Delta t)$ and an electric drive proportional to

$$
\frac{1-\exp(-\gamma\Delta t)}{\gamma}\,\omega_p^2.
$$

The half-filled/cut-cell material factors prevent a purely binary jump at every mixed Yee node. These are numerical approximations to an interface, not a complete interface-conforming electromagnetic formulation.

### 3.3 Perfectly matched layers (PML)

Near each computational boundary, **pmlRate()** applies a cubic damping-rate ramp:

$$
r(d)=\frac{9c}{L}\max(0,1-d/L)^3,
\qquad L=0.8\,\mu\mathrm{m},
$$

where $d$ denotes distance inward from the outer edge. The **damp()** helper forms centered attenuation coefficients

$$
a=\frac{1-r\Delta t/2}{1+r\Delta t/2},\qquad
b=\frac{\Delta t}{1+r\Delta t/2}.
$$

The magnetic field is stored in two split update contributions; electric-field updates use their own damping coefficients. This aims to absorb waves leaving the domain and reduce boundary reflections.

**Evidence limit:** The calibration checks a small backward-to-forward wave ratio in a vacuum reference. The v2 documentation does **not** establish a dedicated PML-thickness/angle convergence study; the 0.8 µm thickness is a design choice, not a proven optimum.

## 4. Source formulation and incident-fluence calibration

### 4.1 Numerical pulse

**makeGrid()** constructs a carrier oscillation of angular frequency

$$
\omega=\frac{2\pi c}{\lambda},
$$

with a Gaussian field envelope

$$
g(t)=\sin[\omega(t-t_0)]
\exp\!\left[-4\ln2\left(\frac{t-t_0}{\tau}\right)^2\right],
$$

where $t_0=65$ fs and $\tau=32$ fs. The injected source also contains a $\Delta t\,\omega$ numerical factor. Its lateral envelope is a broad **super-Gaussian** line profile, $\exp[-(x/5.5\,\mu\mathrm{m})^8]$; this profile is not the same as the 40 µm radius used to infer the energy-per-area target.

### 4.2 Reference fluence

Bertan inferred pulse energy from the power and repetition rate:

$$
E_{\mathrm{pulse}}=\frac{P_{\mathrm{avg}}}{f_{\mathrm{rep}}}
=\frac{1.1}{50{,}000}\,\mathrm{J}=22\,\mu\mathrm{J}.
$$

Assuming a Gaussian **1/e² fluence radius** $w=40$ µm, the implied on-axis fluence is

$$
F_0=\frac{2E_{\mathrm{pulse}}}{\pi w^2}
\approx0.8754\,\mathrm{J/cm^2}.
$$

This interpretation of the spot parameter is an **assumption**, not a separately measured beam profile.

### 4.3 Vacuum calibration calculation

**calibratePulse(fine,p,out)** first runs a vacuum Yee simulation. At a reference plane, it samples approximately time-collocated electric and normalized magnetic fields and projects them onto forward and backward wave characteristics:

$$
E_{\mathrm{forward}}=\frac{E_x-h}{2},\qquad
E_{\mathrm{backward}}=\frac{E_x+h}{2}.
$$

It evaluates the incident pulse fluence approximately as

$$
F_{\mathrm{ref}}=\int \frac{E_{\mathrm{forward}}^2}{Z_0}\,dt,
$$

then calculates the source multiplier

$$
s=\sqrt{\frac{F_0}{F_{\mathrm{ref}}}}.
$$

The report quotes **0.8752 J/cm²** after scaling and about **0.0125%** backward-to-forward fluence. The code saves **Calibration.json** and **Incident_Waveform.csv**.

**Very important:** Bertan preserved inferred **pulse energy per area**, not the original example's duration or optical peak field. Replacing a **5 ns** source with **32 fs** at equal fluence substantially changes peak intensity and potentially carrier-generation physics. The fixed-Drude optical comparison runs with its unscaled numerical source; the calibration multiplier is explicitly used in the later coupled carrier/energy model. These distinctions must remain visible in any future claim of physical predictive accuracy.

## 5. Section 3 — fixed-Drude optical scattering and grid comparison

Bertan executes **opticalComparison()** twice, at coarse and fine horizontal resolution. Each call executes **opticalMarch()** twice, once for the flat surface and once for the Gaussian indentation:

$$
\text{coarse/fine grid}
\rightarrow\text{flat and defect electromagnetic fields}
\rightarrow\text{equal-depth analysis}.
$$

The fixed-Drude model does **not** itself evolve laser-generated carrier density. It isolates a linear prescribed-medium scattering response.

### 5.1 Field-intensity observable

At each time step, the solver interpolates $E_y$ onto the $E_x$ observation locations and accumulates

$$
\langle |E|^2\rangle(x,y)
=\frac{1}{N_t}\sum_{n=1}^{N_t}
\left[E_x^2(x,y,n)+E_y^2(x,y,n)\right].
$$

This is a field-intensity diagnostic, not a directly predicted carrier population or a geometrically displaced surface.

### 5.2 Equal-local-depth comparison

**sampleDepth()** interpolates every column from global coordinate $y$ to the same distance below the local surface:

$$
z_{\mathrm{local}}=y-s(x).
$$

The main comparison uses local depths $(2,\ldots,15)\,dy$, approximately **13.3–99.8 nm**, and selects the lateral profile at $8dy\approx53.2$ nm. This avoids mistaking the deeper position beneath the indentation for a defect-induced field change.

Bertan computes a percentage-difference profile:

$$
D(x)=100\frac{I_{\mathrm{defect}}(x)-I_{\mathrm{flat}}(x)}
{I_{\mathrm{flat}}(x)}.
$$

This is an optical intensity comparison **against a common flat baseline**, not a nonlinear-material diagnostic.

### 5.3 Flank and Fourier diagnostics

For each side of the indentation, Bertan excludes the central region inside three Gaussian standard deviations:

$$
|x|<3\sigma=0.48\,\mu\mathrm{m},
$$

and limits the outer bound to **2.7 µm** from the defect center. The code computes:

- **Flank RMS modulation:** $\mathrm{RMS}(D)=\sqrt{\operatorname{mean}(D^2)}$.
- **Local peaks/troughs:** discrete adjacent-sample extrema and their spacings.
- **FFT:** linearly detrends the flank profile, applies a Hann window, performs a zero-padded FFT, and finds the strongest nonzero frequency.
- **Window-cycle count:** multiplies the identified frequency by the measured flank length.

Zero-padding **interpolates** the spectral curve but **does not improve physical frequency resolution**. Only approximately two repetitions are present per flank, limiting the precision of a claimed period. Peak-finding in this code does not impose a noise-prominence criterion, so a future validation should inspect whether extrema are robust to mesh and signal noise.

### 5.4 Recorded optical results

| Lateral spacing | Reported flank RMS | Reported strongest FFT peak |
| --- | ---: | ---: |
| 53.2 nm | 8.94% | 0.955 cycles/µm |
| 26.6 nm | 8.95% | 0.955 cycles/µm |

This corresponds to a characteristic scale near **1.05 µm** (consistent with the report's roughly 1.0–1.1 µm estimate). The report explicitly notes that only **horizontal** spacing was halved and roughly two oscillations were available per flank. Thus this is a limited grid-sensitivity result, **not proof of experimentally realized LIPSS**.

**Artifacts:** Optical_Coarse.png, Optical_Refined.png, matching profile CSVs and JSON metrics, plus Grid_Comparison.json.

## 6. Section 4 — nonlinear free-carrier dynamics and energy deposition

This stage is a separate simulation. It is **not** merely a graph of the fixed-Drude fields from Section 3.

**coupledMarch()** is executed on the refined grid twice, with all shared laser and material parameters held fixed and only the surface geometry changed. It solves time-marching Maxwell/Drude updates while evolving a free-carrier variable.

### 6.1 Critical density and state variable

Bertan defines the vacuum critical electron density

$$
N_{\mathrm{cr}}=\frac{\varepsilon_0m_e\omega^2}{e^2},
$$

using the electron rest mass, elementary charge, and 1064 nm optical frequency.

The evolving code variable **q** represents

$$
q(x,y,t)=\frac{N_e(x,y,t)}{N_{\mathrm{cr}}}.
$$

A density ratio $q>1$ is possible in this formulation; it does not mean more than 100% of the available atoms are ionized. Its actual upper limit is imposed by the model's **cap**, based on $2.1\times10^{28}$ m$^{-3}$.

### 6.2 Carrier-model parameters

| MATLAB field | Code value | Model role |
| --- | ---: | --- |
| m.alpha | 6.1e-4 | Avalanche coefficient in the chosen intensity normalization |
| m.beta | 1e-99 | Eight-photon generation coefficient |
| m.tau | 250 fs | Carrier trapping/loss time |
| m.gamma | 1e14 s^-1 | Drude collision relaxation rate |
| m.cap | (2.1e28)/Ncr | Maximum normalized electron population |
| m.ionEnergy | 8 ħω | Energy assigned per multiphoton ionization event |
| m.sampleTime | 120 fs | Density-output snapshot time |
| m.scale | calibrated multiplier | Converts numerical field scales into calibrated intensity/energy scales |

The source code attributes the rate-model starting point to **Smith et al., SPIE 68730U (2008), Eq. 7**, and openly states that its ps/ns coefficient regime is **extrapolated to a 32 fs test pulse**. This is among the largest physical uncertainties.

### 6.3 Coupled field/current update

In **coupledMarch()**, the normalized Drude drive is proportional to the evolving free-carrier ratio:

$$
\omega_p^2(t)\ \propto\ \omega^2q(t).
$$

The electric field and carrier-current updates therefore influence each other; this is qualitatively different from a fixed plasma-frequency baseline.

The code updates the electromagnetic fields every FDTD timestep but the ionization/trapping variables only every **eight** electromagnetic steps (parameter **stride = 8**). To reduce carrier-frequency oscillations in the generation law, it passes field intensity through **two causal low-pass accumulators**, **avg1** and **avg2**, with a smoothing factor based on the optical period.

Let $I$ denote the smoothed, calibrated local intensity in the code's normalized intensity units. The generation terms have the structure

$$
G_{\mathrm{photo}}\propto \beta I^8,\qquad
G_{\mathrm{avalanche}}\propto \alpha Iq.
$$

The explicit quantities **piFactor**, **avFactor**, and **iFactor** implement their scale conversion; a temporary normalization $I_{\mathrm{unit}}=10^{17}$ W/m² is used internally.

The bounded implicit population step can be expressed in terms of the code's variable **born** as

$$
q_{\mathrm{new}}=
\frac{q_{\mathrm{old}}+\Delta t_r\,\mathrm{born}}
{1+\Delta t_r(\mathrm{born}/q_{\mathrm{cap}}+1/\tau)},
\qquad \Delta t_r=8\Delta t.
$$

Here **born** includes photoionization and avalanche source terms. The denominator imposes both depletion/saturation and trapping. Material-occupancy masks ensure that the vacuum is not assigned a free-carrier population.

The carrier rate/field coupling is an **exploratory numerical closure**, not a demonstrated quantitatively calibrated transient-electron model for 32 fs fused-silica excitation.

### 6.4 Energy-deposition accounting

Bertan explicitly tracks **two energy channels** over the full ~175 fs optical simulation:

1. **Drude-collision loss:** calculated from a midpoint carrier current and a current-over-population work expression, scaled by the collision frequency and electromagnetic constants.
2. **Photoionization loss:** implemented as an effective implicit optical loss; the code computes the electric-energy reduction associated with that update.

The energy maps **collisions**, **ionization**, and **energy = collisions + ionization** are retained separately for each geometry. **toEx()** re-samples energy represented on $E_y$ cells to the $E_x$ observation grid. The energy output is a **volumetric deposition map, J/m³**.

Bertan also integrates energy across a shallow local-depth window using **sampleDepth()** and the trapezoidal rule:

$$
\overline{Q_A}=
\left\langle \int_{z_1}^{z_2}Q_V(x,z)\,dz\right\rangle_x,
$$

with $z_1\approx13.3$ nm and $z_2\approx99.8$ nm. This converts J/m³ to J/m² for the chosen layer and allows the reported **ionization fraction** to be calculated.

**Crucial distinction:** No one adds electron **density** to deposited **energy**; the quantities have different units. Density changes the constitutive current and absorption physics, which in turn affects the energy map.

### 6.5 Recorded coupled results

| Recorded metric | Flat | Indentation |
| --- | ---: | ---: |
| Peak subsurface $N_e/N_{cr}$ during modeled run | 7.62 | 14.90 |
| Mean $N_e/N_{cr}$ at 53.2 nm local depth, 120 fs | 6.53 | 6.59 |
| Mean deposited energy in 13.3–99.8 nm layer | 111.5 J/m² | 113.5 J/m² |
| Photoionization share of recorded energy | 47.2% | 46.5% |

The report gives electron-density **flank RMS modulation of 5.76%** and energy **flank RMS modulation of 6.08%**. Their strongest reported spatial frequencies were around **1.10 cycles/µm**, corresponding to a characteristic scale near **0.91 µm**. The source report cautions that individual crest spacing is not uniform.

**Artifacts:** Carrier_Density.png, Carrier_Density.json, Carrier_Density_Profiles.csv; Deposited_Energy.png, Deposited_Energy.json, Deposited_Energy_Profiles.csv; the simulation data archive also stores derived metrics and thermal input objects.

## 7. Section 5 — thermal diffusion and surface-recession screen

Section 5 **does not re-solve Maxwell's equations**. Instead, Bertan hands over the collision and total deposited-energy maps generated by Section 4 to **thermalSurface()**.

### 7.1 Thermal properties and domain

The code uses constant fused-silica screening values:

| Thermal parameter | Code value |
| --- | ---: |
| Initial/ambient temperature | 293.15 K |
| Volumetric heat capacity $C_V$ | 1.6e6 J/(m³·K) |
| Thermal diffusivity $D$ | 8e-7 m²/s |
| Density $\rho$ | 2201 kg/m³ |
| Assigned vaporization enthalpy | 12e6 J/kg |
| Tested temperature thresholds | 2800 K, 3000 K, 3500 K |
| Thermal evolution duration | 1 ns |
| Thermal step | 5 ps |

The thermal grid is represented as a **local-depth** rectified cross-section rather than a fully moving conformal material mesh. The heat depth consists of 108 subsurface cell-center levels, about **0.72 µm** in total. **sampleSolid()** interpolates the energy map to this grid and uses a constant extension at the shallowest fully solid node.

### 7.2 Two heat-transfer assumptions

Bertan runs **four thermal histories**:

- Flat surface, **collision energy only**.
- Flat surface, **collision plus ionization energy**.
- Indented surface, **collision energy only**.
- Indented surface, **collision plus ionization energy**.

The second heating assumption is a deliberately hotter **sensitivity case**: it instantly thermalizes all tracked ionization losses. The program does **not** average these cases to produce one definitive temperature.

The initial temperature rise is computed as

$$
T(x,z,0^+)=T_{\mathrm{amb}}+\frac{Q_V(x,z)}{C_V}.
$$

The simplified heat equation is then

$$
\frac{\partial T}{\partial t}
=D\left(\frac{\partial^2 T}{\partial x^2}
+\frac{\partial^2 T}{\partial z^2}\right).
$$

**diffuse()** uses an explicit finite-difference update with insulated/zero-normal-gradient edge treatment. Its stability check is based on

$$
2D\Delta t\left(\frac{1}{\Delta x^2}+\frac{1}{\Delta z^2}\right)<1.
$$

The code also checks approximate thermal energy conservation and that pure diffusion creates no unphysical new maximum or negative temperature rise.

### 7.3 Recession model

**recession()** is not a moving-boundary ablation solver. For each of three chosen temperature thresholds and every thermal frame, Bertan:

1. Finds *surface-connected* cells hotter than the threshold.
2. Calculates their connected hot depth and sensible-energy surplus above the threshold.
3. Converts available excess energy into an enthalpy-limited candidate removal depth.
4. Keeps the **maximum candidate over time**, not the sum over frames, to avoid double counting.

In simplified notation, the candidate depth is limited by

$$
d_{\mathrm{candidate}}\leq
\min\!\left(d_{\mathrm{eligible}},
\frac{\text{surplus energy per area}}
{\rho H_{\mathrm{vap}}-C_V(T_{\mathrm{thr}}-T_{\mathrm{amb}})}\right).
$$

The test's code uses thresholds of **2800, 3000, and 3500 K** and selects 3000 K for its plotted final surface profile. It **does not** simulate interface motion during the optical run, fluid flow, pressure waves, densification, multipulse feedback, or nonthermal ablation.

### 7.4 Reported thermal outcome

| Reported peak temperature | Collision heating | All tracked energy assumed heat |
| --- | ---: | ---: |
| Flat interface | 863 K | 1,281 K |
| Gaussian indentation | 2,158 K | 2,694 K |

All reported peak temperatures were below **2800 K**, the lowest removal criterion. Bertan's model therefore predicted **0 nm evaporation-driven recession** for both geometries after **one pulse**, under these assumptions.

This is a **negative result of the specified model**, not proof that no physical change of any kind occurs in real fused silica under the same nominal fluence.

**Artifacts:** Thermal_Surface.png, Thermal_Surface.json, Thermal_Maps.mat, Surface_Profiles.csv.

## 8. MATLAB architecture: function-by-function map

| Function or main stage | Inputs/outputs and responsibility |
| --- | --- |
| **makeGrid()** | Establishes coarse/fine Yee grids, CFL time steps, source, lateral beam envelope, ROI, and defect-resolution check. |
| **calibratePulse()** | Vacuum reference Maxwell march; forward/backward optical fields, inferred incident fluence, amplitude multiplier, calibration JSON/CSV. |
| **opticalComparison()** | Runs **opticalMarch()** for flat and defect surfaces; applies **saveComparison()**; returns maps and metrics. |
| **opticalMarch()** | Time marches TMz Maxwell + fixed-Drude currents; calculates time-averaged $E_x^2+E_y^2$. |
| **coupledMarch()** | Time marches Maxwell/current dynamics plus evolving normalized free-carrier population, collision energy, and photoionization energy. |
| **sampleDepth()** | Interpolates a 2D response to constant depth relative to each local surface. |
| **saveComparison()** | Produces paired maps, percentage difference, left/right flank curves, FFT spectra, CSV profiles, and compact metrics. |
| **flank()** | Computes RMS modulation, extrema spacing, Hann-windowed zero-padded spectrum, and window-cycle diagnostics. |
| **collisionWork() / ionizationWork() / toEx()** | Compute energy-channel contributions and collocate staggered grid data. |
| **thermalSurface()** | Runs four thermal cases, compares temperatures, calls recession screen, and exports plots/tables/data. |
| **sampleSolid()** | Resamples optical energy in material-relative depth coordinates to the thermal grid. |
| **diffuse()** | Explicit 2D constant-property heat-diffusion solver. |
| **recession()** | Surface-connected threshold and energy-availability removal estimate, not kinetic ablation. |
| **pmlRate() / damp()** | Cubic absorbing-boundary rate and centered time-discretization coefficients. |
| **writeJson()** | Writes numerical summary structs to JSON files. |

The beginning of the file is the **workflow driver**; the many local functions later in the file contain the implementation of the numerical updates. The key pair **flat = coupledMarch(...)** and **defect = coupledMarch(...)** run different geometric cases with the **same** model constants. The subsequent **saveComparison()** calls **analyze already-computed fields**; they do not rerun the physics.

## 9. Output inventory and interpretation

Running the v2 script creates **Results_V2/** beside the MATLAB source, containing (among other outputs):

| File(s) | Meaning |
| --- | --- |
| Calibration.json; Incident_Waveform.csv | Source normalization and forward/backward wave histories. |
| Optical_Coarse.png, Optical_Refined.png | Fixed-Drude field-intensity comparisons, flank analysis, FFT. |
| Optical_Coarse.json, Optical_Refined.json; matching *_Profiles.csv | Optical metrics and raw extracted lateral profiles. |
| Grid_Comparison.json | Horizontal mesh sensitivity: flank RMS and strongest frequencies. |
| Carrier_Density.png, Carrier_Density.json, Carrier_Density_Profiles.csv | Carrier-density maps and comparison metrics. |
| Deposited_Energy.png, Deposited_Energy.json, Deposited_Energy_Profiles.csv | Collision-plus-ionization energy map and diagnostics. |
| Thermal_Surface.png; Thermal_Surface.json; Surface_Profiles.csv | Temperature-screening results and initial/final modeled surface profiles. |
| Thermal_Maps.mat; Simulation_Data.mat | MATLAB data for downstream exploration. |

**Current public GitHub state:** [results/](results/) contains **four PNGs extracted from Bertan's PDF report**, named as report-extracted images. They are *not* evidence that the full native Results_V2 output directory has been committed. The source script and reported numerical write-up are available, but reproduction requires executing MATLAB on a suitable machine.

The 3D visualization variant discussed in earlier project work is a **display variant** of two-dimensional simulation results. It should not be described as a 3D Maxwell solver.

## 10. Verification performed, and what remains open

### Checks built into the code

- Optical timestep satisfies a CFL-like constraint, with Drude-related assertions.
- Chosen defect height/width resolve at least a minimum number of cells.
- Fixed-Drude material skin depth is tested against vertical grid spacing.
- Source calibration requires nonzero forward fluence and limits the computed backward-to-forward ratio.
- FDTD fields are periodically checked for finite magnitudes and numerical bounds.
- Carrier population is checked for finite, nonnegative values below an imposed cap.
- Deposited-energy arrays must be nonnegative and finite.
- Thermal diffusion checks numerical stability, heat-sum conservation, and no new unphysical extrema.
- One optical-grid sensitivity study changes **horizontal** spacing from 53.2 to 26.6 nm.

These are useful **internal numerical checks**; they do not, by themselves, prove physical correctness.

### Most important unresolved questions

1. **Pulse mismatch:** Is a **32 fs**, fluence-matched pulse a scientifically appropriate surrogate for the reference **5 ns** pulse when modeling strongly nonlinear ionization? It generally cannot be treated as dynamically equivalent.
2. **Carrier-rate validity:** The cited coefficients were fitted in ps/ns regimes; they need justification/calibration for 32 fs use.
3. **Field/energy balance:** A more complete energy-conservation and reflection/transmission/absorption study could test the detailed coupled energy accounting.
4. **Numerical convergence:** Vary $dx$, $dy$, $\Delta t$, domain size, PML parameters, and observation windows independently; in particular, the existing grid comparison did **not** refine $dy$.
5. **Scattering geometry:** An ideal 2D Gaussian indentation has infinitely extended out-of-plane structure. A truly isolated 3D pit would require all three spatial coordinates and generally all six electromagnetic components.
6. **LIPSS inference:** FFT peaks from approximately two cycles per flank do not prove stable ripple spacing or actual surface morphology. Surface evolution would require additional, validated physics.
7. **Thermal assumptions:** Constant material properties, instantaneous transfer, and evaporation thresholds are screening approximations rather than full temperature-dependent phase change and material-removal kinetics.
8. **Experimental validation:** No measured electron-density field, absorbed-energy profile, or actual crater/ripple surface topography has been quantitatively matched to this run.

**Do not invent validation numbers or silently upgrade the model's scope.** If another person changes the physics, document the new equations, units, source data, and tests separately from Bertan's original v2 result set.

## 11. Reproduction and proposed continuation workflow

**To reproduce first:**

1. Open [matlab/Kurtsoys_2d_laser_fdtd_v2.m](matlab/Kurtsoys_2d_laser_fdtd_v2.m) in a MATLAB environment with the used figure/export functions. The MATLAB **figure Theme** property requires a sufficiently recent MATLAB release (R2025a or later).
2. Run the script **without altering inputs**; it first writes vacuum calibration and then runs all coarse/fine optical and coupled/thermal stages.
3. Compare the generated **Results_V2** PNGs, JSON metrics, CSV profiles, and MAT data against the [course-report numbers](docs/Technical_Report.md). Treat discrepancies as a reproducibility issue to document, not something to hide.
4. Preserve the source file and baseline outputs before modifying parameters.
5. Only then evaluate sensitivity/validation extensions, one change at a time.

**For a future research phase:** Prioritize model verification and credible experimental inputs before adding extra plotting or deep-learning layers. A true 3D solver, additional carrier physics, a process-optimization routine, or a physics-informed neural network could eventually be useful—but none should be retrospectively described as part of the completed v2 calculations.

## 12. Source provenance and references

The central evidence is **Bertan's MATLAB v2 source** and the [submitted project write-up](docs/Technical_Report.md), which contains the reported metrics. This document intentionally reproduces their terminology and numerical settings.

The report names the following starting research:

1. Rudenko et al., *Scientific Reports* **7**, 12306 (2017), https://doi.org/10.1038/s41598-017-12502-4 — electromagnetic origins of surface/bulk patterns.
2. Smith et al., *Proceedings of SPIE* **6873**, 68730U (2008), https://doi.org/10.1117/12.774620 — cited for the selected carrier-generation model.
3. The original **Assignment 2-2** prompt and professor-supplied MATLAB FDTD examples.
4. Additional materials-property/evaporation sources are referenced as comments inside **thermalSurface()** and in the submitted course report.

References listed above are **source attributions already used in the project**, not claims of newly performed literature verification for this handoff.

## 13. Summary for a professor, employer, or new engineer

Bertan built and analyzed a **2D Maxwell–Drude FDTD simulation** for pulsed-laser interaction with fused silica. He used the same laser and numerical model for flat and Gaussian-indented surfaces, calibrated the incident 32 fs pulse to an inferred energy-per-area reference, examined fixed-Drude optical scattering at two lateral resolutions, and implemented a **coupled free-carrier/energy-deposition calculation**. He then passed separately tracked collision and photoionization energies into a constant-property thermal model with alternative heating assumptions and a threshold/enthalpy recession screen.

The report gives measurable numerical differences in near-surface interference, carrier density, and absorbed energy, with higher local temperatures around the indentation. It predicts **zero evaporation-driven material removal after one pulse** under its selected model. The scientifically defensible achievement is an integrated, documented **exploratory multiphysics computational workflow**, not experimentally verified LIPSS manufacturing or optimized ablation parameters.

---
*Technical handoff prepared from the original v2 MATLAB script and course report. No independent MATLAB run, physical calibration, or experimental comparison was performed while writing this document.*
