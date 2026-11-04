# Scientific limitations and appropriate claims

- **Synthetic parameter recovery:** The near-perfect recovery of four coefficients was obtained against deliberately planted, known targets with exact synthetic training-temperature snapshots used in an observation-assisted Crank–Nicolson constraint. These are not measured PDMS parameters.
- **Thermal data:** PINN temperature targets came from the numerical FDTD model, not thermocouple or high-speed temperature measurements.
- **Depth-to-thermal coupling:** Nine experimental depths are compared with separately trained depth-only corrections. They were not used to train a fully coupled residual PINN that reruns pulse-overlap material removal.
- **Assumed ablation law:** The Task B1 forward map used an assumed 4e6 J/cm³ effective removal energy and a geometric overlap proxy, not independently validated PDMS decomposition kinetics or a moving surface.
- **Identifiability:** The experimental depth sensitivity matrix had numerical rank 3/4 but effective rank 1/4. More optimization does not overcome these observational/model limitations.
- **Small sample:** Nine neighboring fluence/overlap conditions are insufficient to establish out-of-range generalization.
- **Model comparison:** Ridge LOOCV performed slightly better than NN LOOCV (0.655 versus 0.718 µm MAE). The network's extremely low in-sample training error is not evidence of superior generalization.
- **Time averaging and pulse physics:** Early baseline code uses a continuous-average heat input, whereas the laser emits 5 ns pulses at 10 Hz. A pulse-resolved test conserved energy but predicted nonphysical temperatures without ablation/removal terms.
- **Reports and figures:** Vector figures supplied here are redrawings of console metrics, not plots of original saved neural-network iteration logs.

Do not describe the four synthetic coefficients as experimentally identified material constants.
