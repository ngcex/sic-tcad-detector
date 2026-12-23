# lab/

Research spikes. Each directory keeps its own `notes/LOG.md` (commands and numbers).
Nothing in `etna/`, `app/` or `tests/` imports code from `lab/`, but `lab/` is NOT
disposable: `tests/test_measured_cv_preset.py` reads the digitised C-V data in
`lab/cv_gap/notes/` (as does `lab/buffer_profile`), and comments in `etna/` and `tests/`
cite the `lab/*/notes/LOG.md` files as the provenance of calibrated defaults.

## Archived: `lab/gpu_solver` (tag `archive/gpu-solver-lab`)

Removed from the tree on 2026-10-18; recover with
`git checkout archive/gpu-solver-lab -- lab/gpu_solver` (or `git show archive/gpu-solver-lab:lab/gpu_solver/README.md`).

Batched 1D SiC diode solver spike (2026-10-15, Apple M4): can a batched solver on the
Apple GPU make ETNA's bias x doping x temperature sweeps much faster than devsim at the
same accuracy? Yes, 100-10 000x (1 device x 121 biases 1.44 s -> 14 ms; 100 devices x
10 biases 102 s -> 10 ms; CCE 100 x 5 99 s -> 69 ms; errors vs devsim 1e-14 in W,
3e-7 in CCE), but the win came from batching plus compiled float64 CPU code (numba),
not from the GPU: the MLX/Metal float32 path worked and was validated (1e-6 in W) yet
never beat numba at any batch size (B = 1..10 000). Closed negative result for the GPU;
the numba path was promoted to `etna/core/batched/` (run_cv / run_cce and the batch sweeps).

## `lab/neutron_niel`

SiC neutron NIEL normalisation (2026-10-21): NJOY HEATR on ENDF/B-VIII.0, checks against
ASTM E722 / Griffin, an independent elastic integration, the ENDF/B-VII.1 carbon spread
and the spectrum sensitivity of r_n. Data in `data/niel/`, numbers in `notes/LOG.md`.

## `lab/geant4_yd/fig9`

y_F and y_D against depth vs Petringa 2025, Fig. 9 (`digitise.py`, `compare.py`);
protocol and results in `lab/geant4_yd/notes/FIG9_*.md`.

## `lab/geant4_package`

Geant4 study of the photon dosimeter's substrate and package (2026-12-23): job list, run
outputs and analysis; numbers in `notes/LOG.md`.

## `lab/design_opt`

Design optimisation on the batched engine (`etna/design/`, `etna.run_design`, issue #10,
2026-10-21): evaluator throughput, BO vs Sobol on analytic and dosimeter problems, robust
mode, alternative-physics sensitivity of the optimum: `bench/design_bench.py`, numbers in
`notes/LOG.md`.

## `lab/solver2d`

2D numba engine spike (2026-10-16), promoted to `etna/core/engine2d/`; production parity
against devsim lives in `tests/test_engine2d*.py`. See `lab/solver2d/README.md` for the
devsim reference dumps (`notes/*.npz`), which are regenerated on demand, not committed.

## `lab/mc_transport`

Benchmark of the condensed-history energy-deposition sampler (`etna/core/mc_transport.py`,
issue #7, 2026-10-21) against NIST, Landau/Vavilov/Bohr and Cauchy references:
`bench/bench.py`, numbers and decisions in `notes/LOG.md`.

## `lab/geometry2d`

The general 2D engine `etna/core/fv2d` (issue #4, 2026-10-21) handles laterally
non-uniform and axisymmetric devices. These benches cover:

- parity with devsim on the notebook-19 structures;
- mesh convergence and adaptive refinement;
- the choice of linear solver;
- the validity of the axisymmetric proxy;
- whether 3D is tractable.

`tests/test_fv2d.py` reads `notes/devsim_baselines.json` and `notes/devsim_psi.npz`;
regenerate them with `bench/devsim_baselines.py`.

## `lab/mesh_contact`

Contact-cell mesh convergence (issue #4 follow-up, 2026-10-21). An ohmic cathode on the
n- epi (the ALT_STACK structures, the legacy-stack planar diode) makes the CCE converge
at first order in the contact cell: the builders now default to a graded depth mesh
(`etna/core/contact_mesh.py`, `depth_mesh="legacy"` keeps the old one). The default n+
stack is checked and not affected. Benches: `default_1d.py`, `default_2d.py`,
`alt_cathode_study.py` (reference by uniform bisection + Richardson), `nb19_metrics.py`,
`telescope_devsim.py`, `gr_devsim_50v.py`; numbers in `notes/LOG.md`.

## `lab/uq`

Bench of `etna.uq` / `etna.run_uq` (issue #11, 2026-10-21): Ishigami convergence of the
Sobol' estimators against the closed form, throughput (samples/s) of every observable on
the batched engines, and the bands / indices of the default dosimeter: `bench.py`,
numbers in `notes/LOG.md`.

## `lab/theory_manual`

Worked examples of `docs/THEORY.md` (2026-10-21): `worked_examples.py` has one function per
chapter that evaluates the documented code path next to the hand formula (device and
electrostatics in `device_example.py`); a few seconds each after numba compilation. The run quoted in
the manual is in `notes/LOG.md`.

## `lab/fv3d`

3D Poisson on tensor grids, `etna/core/fv3d` (issue #4 follow-up, 2026-10-21): column
lattices and square-cell microdosimeters. Benches: `validate.py` (fv2d parity, analytic,
order of accuracy), `convergence.py` (Richardson), `scaling.py` (vs SuperLU,
tractability), `design_maps.py` (depletion voltage vs pitch / radius against the
axisymmetric proxy, low-field map), `gpu_smoother.py` (MLX, run with `--with mlx`).
Numbers in `notes/LOG.md`.

## `lab/geant4_yd`

y_D of 62 MeV protons in the default SiC SV with Geant4 (2026-12-22): three hadronic
models at 5e7 primaries, dependence on the largest accepted event, and the offset of the
cheap variant used for the statistics. `bench/yd_study.py` reuses
`scripts/geant4_microdosimeter.py`; numbers in `notes/LOG.md`.
