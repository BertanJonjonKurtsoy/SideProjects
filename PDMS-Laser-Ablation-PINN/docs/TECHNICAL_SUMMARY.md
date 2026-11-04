# Technical summary

## Problem

Simulate one-dimensional transient laser heating of polydimethylsiloxane (PDMS) and evaluate whether physics-constrained neural networks can estimate unknown corrections and improve depth predictions.

## Physical formulation

A Crank–Nicolson finite-difference implementation approximates the heat balance:

```text
rho * Cp * dT/dt = k * d²T/dz² + q_known(z,t) + R_H(z,t)
q_known(z,t) = (1-R) * I(t) * alpha * exp(-alpha*z)
```

In the discrete update, a separate temperature-closure term `R_T` is added in kelvin per step. The four-coefficient synthetic experiment uses two assumed shapes for `R_H` and two for `R_T`, trained jointly with a neural temperature representation.

## Validation

1. A PINN recovers a known FDTD thermal diffusivity with 1.186% relative error.
2. Two-amplitude synthetic validation improves from closure-amplitude error about 29.1% to near-zero after observation-assisted CN refinement.
3. A four-amplitude model recovers planted values `[+0.28, +0.20, +0.21, -0.16]` with reported relative errors `[0.000%, 0.003%, 0.004%, 0.007%]`, with 0.971 K held-out temperature RMSE. The synthetic sensitivity basis has rank 4/4, condition number 8.73.
4. For the experimental nine depths, a heuristic energy-equivalent removal and geometric overlap model performed poorly (15.353 µm MAE) and produced an effectively rank-one sensitivity matrix. This did *not* support unique experimental identification of four coefficients.
5. Nine-fold leave-one-out depth correction gives NN MAE 0.718 µm, ridge MAE 0.655 µm, compared with 3.778 µm for the reported uncorrected FDTD depths.

## Interpretation

The four-coefficient PINN is a validated architecture for *synthetic observation-assisted* recovery, not proof that physical heat-source and temperature residual fields have been measured. Experimentally constrained identification would require more defensible laser exposure and ablation physics and likely spatial/temporal thermal observations.
