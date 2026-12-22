# lab/mms: order of accuracy of the 1D solvers by manufactured solutions

Closes `docs/VV_REPORT.md` section 6 item 4. Tests: `tests/test_mms_1d.py` (the
manufactured cases and solver wrappers live there; this bench imports them).

## 2026-12-22

Command (repository root): `PYTHONPATH=. uv run python lab/mms/bench.py`

### Set-up

- Uniform mesh, L = 10 um, 40 to 640 cells (4 bisections), 300 K, constant mobilities
  800 / 400 cm2/Vs, SRH tau = 1e-8 s, ohmic contacts. Max-norm errors.
- Shape s = sin(pi x/L) + 0.3 sin(2 pi x/L): s = s'' = 0 at both ends, so the exact
  state is neutral at the contacts, as the ohmic conditions impose.
- Poisson: psi = V_t ln(N0/n_i) + 3 V_t s, equilibrium carriers, N0 = 1e13 cm-3.
- DD: n = S(1+w)/(2 mu_n), p = S(1-w)/(2 mu_p), w = 1 - s/2. One G(x) drives both
  continuity equations, so Jn + Jp must be constant; with S = mu_n n + mu_p p constant
  this gives psi = V_t w - J x/(q S) in closed form. Bias 0.5 V.
- Inputs used: `donor_table` (one knot per node, no interpolation error) and G(x), which
  must change sign (-4.4e21 to +3.0e21 cm-3 s-1). Neither solver clips a negative G.
- Batched: `PoissonBatch`, `ContinuityBatch`. devsim: a uniform mesh built in the test,
  then `setup_poisson`, `setup_sic_drift_diffusion`, `add_generation_to_dd`. Both start
  from their own neutral guess / equilibrium, not from the exact solution.

Gates, fixed before the first run: Poisson order in [1.8, 2.2], DD order >= 1.8, on every
pair of successive meshes. They were not changed, and neither were the cases.

### Result: second order, gates met

| case      | solver  | psi error / V_t, 40 -> 640 cells | orders (psi, n, p; all pairs) |
| --------- | ------- | -------------------------------- | ----------------------------- |
| Poisson   | batched | 2.56e-4 -> 1.00e-6               | 1.997-2.001                   |
| Poisson   | devsim  | 2.56e-4 -> 1.00e-6               | 1.997-2.001                   |
| DD, 0.5 V | batched | 3.18e-3 -> 1.24e-5               | 1.992-2.000                   |
| DD, 0.5 V | devsim  | 3.18e-3 -> 1.24e-5               | 1.992-2.000                   |

Tightening the batched tolerance from 1e-10 to 1e-11 moves the errors by < 3e-5 relative.

### Negative controls

Scaling the Poisson doping or the DD source by 1.01 stops the convergence: the psi error
stays at about 1e-2 V_t and the order falls to about 0 (batched).

### Finding: the order holds only once the drift per cell is of order V_t

Same DD case at a higher bias (batched, order of psi on successive pairs):

| bias  | drift per cell, 40 -> 640 cells | order                      |
| ----- | ------------------------------- | -------------------------- |
| 0.5 V | 0.48 -> 0.03 V_t                | 2.000, 2.000, 2.000, 2.000 |
| 5 V   | 4.8 -> 0.30 V_t                 | 1.730, 1.913, 1.976, 1.994 |
| 20 V  | 19 -> 1.2 V_t                   | 1.191, 1.406, 1.714, 1.907 |

The first pairs at 5 V and 20 V are below 1.8. They are not in the gate, which was set on
the 0.5 V case. This is the known behaviour of Scharfetter-Gummel: it tends to first-order
upwinding when the potential drop per cell is much larger than V_t, and the order climbs
back towards 2 as the cells are refined.

### Not covered

Doping steps and graded meshes (the production mesh is first order, VV section 4.2),
field-dependent mobility, incomplete ionization, charged traps, Auger, Schottky anode.
