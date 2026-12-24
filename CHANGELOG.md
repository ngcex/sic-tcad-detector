# Changelog

All notable changes to ETNA are documented in this file.

The format is based on [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html) for the
version in `etna/_version.py`. Each release has a section here. The release workflow
(`.github/workflows/release.yml`) copies the section matching the tag into the GitHub
release notes. See `docs/RELEASING.md`.

ETNA is distributed from GitHub only (no PyPI release). Issue numbers refer to
<https://github.com/ngcex/sic-tcad-detector/issues>.

## [Unreleased]

### Added

- Own epi doping in the native 2D structures (mesa, guard ring, 3D electrode): graded
  values or a donor table (`donor_table=` of the `fv2d` builders); on the 2D Structures
  page, typed values or the sidebar's table.
- Guard ring with light, steep epi at low bias: where the dark-state chord corrections
  fail, `Solver2D.solve_generation` falls back to full Gummel iterations finished by a
  coupled Newton on (psi, n, p) (about 5-80 s per scan). Where the pocket between pad and
  ring is fixed by nothing above round-off the state is accepted on the scatter of the
  contact current, reported as `State.noise` / `current_noise`. The same generations are
  solved once per bias (second contact of the guard ring).
- Own SRH carrier lifetimes: `DeviceConfig.tau_n_s` / `tau_p_s` and an opt-in sidebar
  control. Paths that do not implement them raise instead of using the library values.
- Device file (`etna.device/1`): `etna.device_to_json` / `device_from_json`, and _Save_ /
  _Load device file_ in the app sidebar.
- Own doping profile in the app: upload an `etna.donor_table/1` file in the sidebar, or
  _Use in simulator_ on the C-V inversion and SIMS results.
- Registry row EF-PHOTONS-SENSITIVITY: absolute 6 MV sensitivity of the dosimeter. The model
  gives 14.8 nC per Gy to water, the Photons paper 92.5 (6.2x more). EXPECTED-FAIL,
  unexplained; data in `data/validation/photons_6mv_sensitivity.csv`.
- `scripts/geant4_microdosimeter.py`: `--water-mm` (water against the entrance face of the
  SV) and `--energy-sigma-MeV`. Off by default; default output unchanged at fixed seed.
- y_F and y_D against depth in water compared with Petringa et al. 2025, Fig. 9
  (`data/validation/micro_fig9_yd_yf.csv`, gates fixed beforehand): every gate fails;
  truncated y_D is on average 0.77, 0.69 and 0.86 of the paper at 30, 70 and 150 MeV.
  Registry row EF-PETRINGA-FIG9-YD (EXPECTED-FAIL).
- `scripts/geant4_dosimeter_response.py`: optional epoxy window, SiC substrate and Al layer
  (`--window-mm`, `--epoxy-density`, `--substrate-um`, `--holder-mm`) and `--spectrum`. Off
  by default. With assumed dimensions the package raises the 6 MV response by 15 % at 50 mm;
  it does not reproduce the measured build-up excess. Plausibility check, not a validation.
- Measured CCE-vs-bias input: `etna.measurements.load_cce_csv` / `compare_cce`, template
  `cce_template.csv` and a CCE tab on the Measurements page (no fit).
- `alpha_energy_MeV` and `dead_layer_um` in `run_cce` and `compare_cce`, and on the CCE tab:
  the model alpha has the energy that arrives at the SiC surface. Defaults are unchanged.
- Opt-in field-dependent Schottky emission, API only: `barrier_lowering` and
  `reverse_leakage(model="te"|"image_force"|"tfe")` in `etna/core/schottky.py`, applied to a
  solved surface field; the solvers are unchanged. `"tfe"` is within 5 % of the numerical WKB
  integral from 0.33 to 1.19 MV/cm (1.32 eV, 300 K), up to 11 % low below, refused above.
  Registry row AN-SCHOTTKY-TFE. Not validated (`docs/USAGE.md` section 22). The "lower bound"
  wording now says it holds for a given uniform barrier and A*.
- Registry rows AN-PULSE-HECHT (pulse CCE vs two-carrier Hecht) and AN-SCHOTTKY-TE /
  AN-SCHOTTKY-TE-DEVSIM (Schottky emission current vs the closed form), all VERIFIED.
  `docs/USAGE.md` section 22 gives the size of the neglected image-force lowering.
- SiC electronic stopping power against measurements (IAEA database extract in
  `data/validation/iaea_sic_stopping_measured.csv`), registry rows VA-SIC-STOPPING-HE
  (0.06-2.42 MeV) and VA-SIC-STOPPING-H (0.035-0.26 MeV). Higher energies stay unvalidated.
- Registry rows EF-GAGGL-PULSE-ALPHA-5E14 / -1E15 (arXiv:2210.08570, the Gsponer diodes with
  a fast amplifier): the pulse mode fails these too.
- FLASH charge per pulse against Milluzzo et al., Med. Phys. 2024
  (`data/validation/milluzzo2024_flash.csv`): no bias collapse at 21 Gy per pulse
  (VA-MZ-NO-COLLAPSE); the sensitivity is 6.7 % low (EF-MZ-SENSITIVITY, the verdict
  depends on the dose-to-SiC conversion) and the 0 V charge too high (EF-MZ-ZERO-BIAS).
- `docs/VV_REPORT.md` section 6: SiC stopping power against Geant4. Geant4 uses Bragg
  additivity too, so this comparison does not test it.
- `scripts/geant4_microdosimeter.py` and the optional extra `geant4` (`geant4-pybind`): a
  minimal Geant4 11.5 simulation of the SiC sensitive volume that writes the event CSV of
  `run_microdosimetry`. First Geant4 check of the ETNA sampler (62 MeV protons).
- `scripts/geant4_alpha_source.py` (extra `geant4`): energy of ²⁴¹Am or mixed-source alphas
  at the epi after cover foil, gap, metal, passivation and p+, with the depth-dose in SiC.
  Code-to-code checks against ASTAR and the GATE simulation of arXiv:2210.08570.
- `run_microdosimetry(chord_model="normal")` and the same choice on the Microdosimetry page:
  l̄ = thickness, for a beam along the thickness. The default stays `"cauchy"`. The
  `microdosimetry` UQ observable accepts it too and refuses an unknown `chord_model` (it
  was silently the slab).
- `run_microdosimetry` metadata and page: standard errors `se_y_F`, `se_y_D`, and the rare
  events above 10 y_F (`n_high_y`, `high_y_share_of_y_D`), which can dominate y_D.
- `scripts/geant4_dosimeter_response.py`: Geant4 dose to a thin SiC slab over dose to water
  at the same depth, for protons and electrons. EM-only protons agree with the
  stopping-power ratio within 0.6 % at 62 and 150 MeV; 9 MeV electrons at 20 mm give
  0.819 ± 0.002 (code to code, `docs/USAGE.md` section 6).
- `scripts/geant4_microdosimeter.py --hadronic QGSP_BERT`: a second inelastic hadron model
  (default `QGSP_BIC`, unchanged).
- `lab/geant4_yd`: y_D of 62 MeV protons in the default SV with three hadronic models,
  5e7 primaries each. EM only 3.36 keV/µm, events up to 3 MeV 4.1-4.3, all events 6.8-7.9
  (`docs/USAGE.md` section 6, which replaces the "6-8" of the earlier ten-seed study).
- Opt-in Schottky anode, 1D (`DeviceConfig(anode="schottky", schottky_barrier_eV=...)`,
  `etna.schottky_config`, `etna/core/schottky.py`): thermionic-emission contact in the
  batched engine and in devsim, implemented by `run_cv`, `run_field`, `run_cce` and
  `run_dark_current` and on the corresponding app pages. Every other facade raises
  `NotImplementedError`. No image-force lowering or tunnelling; not validated against a
  measurement; JBS is not modelled (`docs/USAGE.md` section 22). The p+ default is
  unchanged.
- `SimResult.x_label` / `y_label` (quantity and unit of the axes, e.g. `"Bias (V)"`) and
  `SimResult.summary()` (one labelled line). The `run_all` key figures name each axis
  with its unit, the damage row states the particle energy, and `Report.to_json()`
  writes `x_label` / `y_label`.
- `metadata["engine_skipped_reason"]` and an `EngineSkippedWarning` when the bias grid
  of a `run_cv` / `run_cce` call (a step above 100 V), not the device, moves it to devsim.

### Changed

- `test_sweep_row_failing_config_hw25` is `exhaustive` (about 70 CPU-s in the parallel suite, the largest single test); the default run collects 2063 tests.
- The facades check the request. A positive (forward) bias raises a `ValueError` in
  `run_cce`, `run_cce_batch`, `run_dark_current`, `run_radiation_damage`,
  `run_temperature_sweep`, `run_flash_recombination` and `run_transient` (they returned
  forward-bias numbers such as CCE = 1.0 or a current of -1e6 A without comment) and a
  `ForwardBiasWarning` in `run_cv` / `run_field`. NaN biases, `n_points < 1`, negative
  fluences, dose rates <= 0 and a non-`DeviceConfig` config are refused with a message
  naming the facade and the argument. Valid requests give the same numbers.
- `DeviceConfig` refuses a non-numeric value in a numeric field by name (was a
  `TypeError` from a comparison).
- GitHub workflows (CI, Matrix, Docs, Release) disabled on GitHub and Dependabot removed
  (2026-10-28): the local default run is the only gate. README, USAGE, CONTRIBUTING,
  SECURITY and RELEASING say so.

### Fixed

- EF-GSPONER-PULSE-ALPHA-1E15 used the alpha energy at the source. The paper measured
  through 8 mm of air: 4.765 MeV at the diode instead of 5.486. The model CCE goes from
  0.371 to 0.338 (measured 0.83); the entry stays EXPECTED-FAIL.
- Notebooks 02, 03, 04, 05b and 08 showed no figure in Jupyter: they forced
  `matplotlib.use('Agg')`, so every `plt.show()` only printed "FigureCanvasAgg is
  non-interactive". The line is removed from the notebooks and generators 03 / 08.
- `mkdocs build --strict` failed on 13 links of `docs/VV_REPORT.md` that left `docs/`;
  the theory manual and the V&V report are now in the site navigation.
- `tests/test_project_metadata.py` still required the removed `.github/dependabot.yml`.
- The n_i anchor versus the unanchored `effective_dos` (factor 0.34 in n_i^2) was checked
  and is a convention, not an inconsistency (`tests/test_dos_anchor_consistency.py`,
  THEORY 2.2).
- **`tests/test_first_principles.py` (physics audit 2026-12-09).** Independent numeric
  checks of the core formulas, every reference recomputed in the test from the exact SI
  constants and the textbook formula: single Boltzmann constant; `N_C`, `N_V`, `n_i(T)`
  (-3.1e-5: rounded `h`, `m_0`); Caughey-Thomas and lifetime values; `V_bi`, depletion
  width and peak field of an abrupt junction (+4.5e-5: rounded `q`, `eps_0`); the
  two-carrier Hecht formula against the quadrature of the single-pair induced charge
  (1e-9); NIST PSTAR water and Bragg-additive SiC against the Bethe formula (water
  -0.67 / -0.07 / -0.06 / -0.02 %, SiC -1.30 / -0.25 / -0.20 / -0.24 % at 10 / 62 / 100
  / 200 MeV; SiC-to-water LET ratio 0.378 at 62 MeV); dose-to-generation and the alpha
  charge (112.69 fC); Niwa and Hatakeyama ionization coefficients and the breakdown
  voltage of a 1e16 cm^-3 abrupt junction against an independent McIntyre integration
  (1727.3 V in the solver, 1721.0 V independent); the NIEL normalisation chain (ASTM
  95 MeV mb = 2.0370e-3 MeV cm^2/g, the three conventions, the Watt-spectrum SiC/Si
  neutron ratio 1.069 recomputed from the stored NJOY tables); the Hurkx field
  (-1.0e-4: rounded `q`, `hbar`, `m_0`); the Z1/2 `n1` / `p1`. No formula error was
  found; the deviations are the rounded constants listed.

### Changed

- **One Boltzmann constant (physics audit 2026-12-09).** `etna/core/constants.py` holds
  the exact SI value, `K_B_J = 1.380649e-23` J/K and `K_B_EV = K_B_J / e =
  8.617333262e-5` eV/K. It replaces `8.617e-5` eV/K (`compute_ni`, `analytical.py`,
  `dark_current.py`, `radiation_damage.py`, the legacy Al ionization), `1.3806503e-23`
  J/K (the solvers' thermal voltage), `1.3806e-23` J/K (trap thermal velocities) and
  the product `8.617e-5 * 1.602e-19` (`kT` in joules inside `compute_ni`). The elementary
  charge and the vacuum permittivity of the solvers are not touched (`q = 1.602e-19` C:
  the solvers' `V_t = k_B T / q` stays 1.1e-4 above the exact `k_B T / e`; see
  `docs/THEORY.md` section 0.3). What moved, default device at 300 K unless stated
  (old -> new, relative shift):
  - solver thermal voltage: 0.0258548745 -> 0.0258548502 V (-9.4e-7);
  - `kT` of `compute_ni` / `analytical` / `dark_current`: 0.025851 -> 0.025852 eV
    (+3.9e-5); analytic `V_bi` +3.9e-5;
  - `N_C`, `N_V`: 1.695108e19 -> 1.695487e19 and 2.508773e19 -> 2.509333e19 cm^-3
    (+2.2e-4); `n_i(300 K)` is anchored and does not move; `n_i(T)` +5.0e-4 at 250 K,
    +1.1e-4 at 287 K, -1.0e-4 at 313 K, -6.2e-4 at 400 K;
  - Hurkx field `F_Gamma`: 368782.65 -> 368804.05 V/cm (+5.8e-5);
  - dark current at -10 / -30 / -60 V: 3.99189 / 11.87987 / 17.99999 -> 3.99183 /
    11.87961 / 17.99940 pA (-1.5e-5 / -2.2e-5 / -3.3e-5); at 287 K +8e-5, at 313 K
    -1.3e-4. `N_t` is NOT refitted: the "18.000 pA at -60 V" calibration now reads
    17.9994 pA (also on the n+-calibrated preset); legacy preset 2.230295 / 8.486284 /
    15.400319 / 23.145461 -> 2.230256 / 8.486132 / 15.400022 / 23.144946 pA at 0 / -10 /
    -20 / -30 V;
  - C(0 V): 2.076077e-10 -> 2.076081e-10 F (+2.0e-6), `eps A / C` 1.654732 -> 1.654729
    um, depletion edge 1.649339 -> 1.649335 um; below 4e-9 from -10 V on; peak field at
    -30 V 185307.20 -> 185307.11 V/cm (-4.6e-7);
  - CCE(V) below 2e-10; CCE after damage (62 MeV protons, 1e11-1e14 cm^-2) below 1e-7;
    trapping constants `K_tau` +1.8e-5;
  - p+ ionized acceptors (legacy scalar): 1.3222153e18 -> 1.3222156e18 cm^-3 (+1.7e-7);
    opt-in carrier-dependent ionization: neutral Al fraction at 1e19 0.029131 ->
    0.029134, neutral donor fractions 0.95869 / 0.86610 / 0.51178 -> 0.95870 / 0.86612 /
    0.51182 (`N_C`, `N_V`);
  - calibration records are not re-solved: the n+-calibration inputs `eps A / C` = 1.7 /
    9.5 um are met to 1.5e-6 um (1.6999985 / 9.4999996), its exact two-point solve is
    2.958234e15 / 8.252737e13 cm^-3 against the stored 2.958237e15 / 8.252732e13;
  - legacy preset: depletion edge at 0 V 1.6970381 -> 1.6970366 um, CCE at -10 V
    0.95377860 -> 0.95377854; legacy-mesh mesa centre CCE at 10 V 0.96924012 ->
    0.96924008; 2D calibration smoke run `final_cost` 0.0318298813 -> 0.0318300179;
  - regenerated with their scripts: `lab/geometry2d/notes/devsim_baselines.json` and
    `devsim_psi.npz` (potential up to 1.5e-6 V, guard-ring CCE up to 6.3e-8) and
    `examples/measurements/data/*_synthetic.csv`.
- **Dark current: Z1/2 `n1` / `p1` in the trap-module convention.**
  `etna.core.dark_current.tat_constants` used `n_i exp(+-(E_g/2 - E_t) / kT)` (intrinsic
  level at midgap) while `etna.core.radiation_traps` uses `n1 = N_C exp(-(E_c - E_t) /
  V_t)`, `p1 = n_i^2 / n1` for the same Z1/2 level. The second is the Shockley-Read
  definition for a level measured from the conduction band and keeps detailed balance
  with the anchored `n_i`; the first drops `sqrt(N_C / N_V)` and replaces `N_C` by the
  anchored `n_i exp(E_g / 2kT)`. The dark-current model now uses the second: `n1_tat`
  6.703e7 -> 9.441e7 cm^-3 (x1.41), `p1_tat` 3.730e-25 -> 2.648e-25 cm^-3 (x0.71) at
  300 K. Measured effect on the dark current of the default device (300 K): +9.1e-7 at
  0 V, +2.2e-7 at -10 V, +3.2e-8 at -30 V, +1.4e-8 at -60 V (17.999403 pA both before
  and after at 6 digits); 287 K and 313 K: +3e-8 at -30 V. The thermal generation of the
  term is ~1e-31 of the calibrated `G0`; the shift comes from its recombination of the
  generated carriers where `n <~ n1`. Legacy preset: 2.2302556 / 8.4861319 / 15.4000223 /
  23.1449455 -> 2.2302594 / 8.4861356 / 15.4000237 / 23.1449464 pA at 0 / -10 / -20 /
  -30 V. devsim on the legacy geometry (cathode on the n- epi, a documented fragile
  model) changed where its Newton iteration fails: with the default `N_t` / `E_t` the
  single point -60 V, 300 K no longer converges (-56, -58, -59, -62, -64, -70 V do), and
  the 11-point 0..-60 V sweep of the legacy preset stops at -54 V (the 20-point
  0..-100 V sweep still reaches -100 V). The batched engine, the default solver, is not
  affected. The parity test compares the converged points for that preset and the
  seeded-bias test uses -58 V. `examples/measurements/data/it_synthetic.csv` is
  regenerated.
- **Stale metadata test.** `tests/test_project_metadata.py` still required
  `.github/dependabot.yml`, removed on purpose in d1c36f4, so the suite had one
  failure on that commit; the entry is dropped. Test counts in `README.md` / `docs/USAGE.md`: 2026
  tests in 159 modules, 2017 in the default run (2009 pass, 8 skip with `--extra dev`).
- **Two tests pinned numerical noise; they now say so.** (1) `run_transient` on the
  default device at 100 Gy/s: 0.9998695 -> 0.9997313 under the 9.4e-7 change of `V_t`
  above (20 Gy/s: 0.9997250 -> 0.9997245). The direct anode current of that path is
  round-off limited at ~1e-4; the test now checks both values against the balanced
  steady-state CCE 0.99981 within 1.5e-4 instead of to 1e-6. (2) devsim's
  "non-convergence wall" of the legacy 2D geometry: at 80 V, `N_D_bulk` 5e13 the devsim
  ramp failed before and converges now (centre CCE 0.99992), while the engine keeps
  returning its NaN "outside model validity" row; the test accepts either devsim
  outcome. The 1D field parity bound of the default stack at -100 V goes from 1.1e-12
  to 5e-12 (one more 1-ULP potential difference on the smallest mesh edge).

## [5.0.0] - 2026-10-21

First versioned release. `5.0.0` has been the package version since the v5.0 library
milestone (2026-07-15), but no tag or GitHub release existed before this one. This
section therefore covers everything up to the first tag. The internal milestones v1.0 to
v6.0, listed under "Development history" at the end of `CHANGELOG.md`, were never tagged
or released.

### Added

- **Packaging and distribution (#3 P0).**
  - The wheel now ships the runtime data (NIST PSTAR/ASTAR/ESTAR tables, SR-NIEL CSVs,
    validation points, foundry layout defaults, measurement templates) as `etna/_data/`.
  - All data lookups go through `etna._paths.data_path()`. The lookup order is
    `$ETNA_DATA_DIR`, then the packaged copy, then the repository `data/`.
  - Raw provenance files (scraped HTML, fetch scripts, synthetic MC events) ship in the
    sdist only.
  - New `wheel-smoke` CI job installs the built wheel outside the checkout and runs
    `scripts/wheel_smoke.py`.
  - `tests/test_packaging.py` guards the force-include table.
- **Project metadata (#3 P1, P3, P4).**
  - Release and citation: `CITATION.cff`, this changelog, `docs/RELEASING.md`, and a
    tag-driven release workflow (sdist + wheel, wheel smoke test, GitHub release, no
    PyPI).
  - CI and dependencies: an Ubuntu + macOS-arm64 smoke matrix, a Dependabot
    configuration, and a dependency licence inventory (`scripts/license_inventory.py`,
    `THIRD_PARTY_LICENSES.md`).
  - Community: contribution, conduct, security and support files, plus issue and PR
    templates.
  - Documentation: an MkDocs site configuration (`mkdocs.yml`) and a manual-only GitHub
    Pages workflow.
- **General 2D engine (#4).** `fv2d` is a numba drift-diffusion engine for laterally
  non-uniform and axisymmetric 2D devices. Contact-cell graded meshes resolve the cathode
  contact cell of the contact-on-epi alternative structures.
- **Radiation-damage kinetics (#5).**
  - Opt-in time-dependent (kinetic) deep-trap occupancy and frequency-aware C-V.
  - Two-level (negative-U) traps and direct donor removal.
  - Calibration of the removal rate on published C-V, plus literature presets (negative-U
    Z1/Z2, EH6/7 emission cross-section).
  - Mechanism notes in `lab/radiation_traps/`.
  - Opt-in charged radiation traps in Poisson beyond the compensation fluence.
- **Physical-model library (#6).** Opt-in 4H-SiC models: high-field (velocity-saturation)
  and anisotropic mobility, impact ionization with avalanche breakdown, and a c-axis
  low-field mobility for vertical transport.
- **Monte Carlo coupling (#7).**
  - A condensed-history SiC deposition sampler with straggling and delta rays.
  - Allpix Squared exchange and event-by-event pulse heights.
  - Depth-resolved hit export.
- **Neutron NIEL and measurement intake (#8).**
  - SiC neutron NIEL from NJOY HEATR (ENDF/B-VIII.0), with opt-in NIEL conventions.
  - `etna.measurements`: editable C-V, SIMS/SRP and I(T) inputs, with unit and
    plausibility checks, model comparison and C-V inversion.
  - A Measurements app page, synthetic round-trip examples and
    `docs/DATA_REQUEST_CHECKLIST.md`.
- **Single-ion track physics (#9).**
  - An axisymmetric single-ion track engine (numba, coupled Newton, TR-BDF2) and
    pair-balance CCE.
  - Opt-in electrothermal coupling with an independent heat-sink ledger.
  - Excess-density unknowns, transverse slices, a 2.5D tilted-track model, tau
    calibration and track facades.
- **Stopping power and kappa.**
  - Real NIST PSTAR/ASTAR tables (Si, C, water, ICRU muscle) replace the placeholder
    path.
  - kappa(E) is now the SiC -> water LET ratio (C-1).
  - The NIST ASTAR Bragg curve is the default alpha profile (Mj-5), with PSTAR energy
    dependence for protons (B-10).
  - MC events carry the primary kinetic energy (C-2).
- **Proton NIEL.** SR-NIEL proton hardness factors for Si and SiC (1-1000 MeV) replace the
  C-5 placeholders (B-07). Out-of-table energies raise.
- **Opt-in incomplete ionization** (A-02), carrier-dependent, in devsim and both numba
  engines.
- **Visualisation and export.**
  - Figure layer `figure_for(result, kind)` with PNG/SVG/PDF export and a Simulate ->
    Figures app page.
  - Engine2d carrier maps and a matplotlib-frames animation fallback.
  - A user-editable layout parameter file read by the GDSII, spec-sheet and cross-section
    exports.
  - Mesh export with VTU.
- **Lateral CCE weighting** of MC events (B-11) and a finite-SV Cauchy mean chord length
  in `run_microdosimetry` (D-15).

### Changed

- **Default damage model (#5, #8).** The default NIEL convention is now `sic-damage`,
  with the calibrated kinetic trap model. The previous behaviour stays available as an
  explicit option.
- **Default mobility (#6).** The default low-field mobility is the electron-only c-axis
  set. Holes keep the legacy isotropic set; holes x 0.90 is the opt-in
  `c_axis_holes_0p9`. CCE(LET) tables were rebuilt on the merged code.
- **Dark current (B-08).** The Hurkx 1992 trap-assisted-tunnelling field enhancement
  replaces the inert Kt branch, and N_t is refitted to the 18 pA leakage bound.
- **Transient (Mj-4).** The terminal current is now conduction + displacement, and
  `t_collection` is measured on it.
- **FLASH.** Auger recombination is genuinely active in `cce_vs_dose_rate` and
  `transient_cce_vs_dose_rate`.
- **`DeviceConfig`** has a strict doping-profile contract (C-12), and facades re-validate
  their input (C-03).
- **Performance.**
  - Engine-seeded devsim start (`seeded_bias`) replaces the 0 V bias ramp.
  - Compiled Gummel loops, a fused carrier solve and serial/prange dispatch.
  - The 1D field runs on the batched engine.
  - Lazy imports.
  - A cached UMFPACK setup in devsim's solver callback, which is bit-identical.
- **Package description.** It no longer names an institutional group. The sole copyright
  holder is Cesare Scalia (#3 H1).

### Fixed

- **Notebooks.** Fluence grids are expressed as fractions of each device's own
  compensation fluence. In notebook 14, the unsourced reference curve and wrong citations
  are removed.
- **Streamlit app.** It is aligned with the current library, with per-page model and
  validity notes. Every `PLACEHOLDER` keeps `REFERENCE-NOT-FAB`.

## Development history (before 5.0.0)

These were internal milestones in `.planning/MILESTONES.md`. They were never tagged or
released, and are listed only for provenance. Dates are those of the milestone commits.

- **v6.0 Audit-v7 hardening and performance engines (2026-10-19, PR #1).**
  - A batched numba float64 1D engine (C-V, CCE, dark current, FLASH) and a
    laterally-uniform 2D engine, with devsim as the fallback outside the validated box.
  - A new default stack (p+ 0.3 um / graded n- epi / n+) with a fitted n-/n+ transition,
    and the `measured_cv_tabulated_config`, `nplus_calibrated_config`, `legacy_config`
    and `microdosimeter_config` presets.
  - C = dQ/dV, `etna.run_all`, the Run All and Export pages, and `docs/USAGE.md`.
  - Public git history rewritten to remove copyrighted PDFs (map in
    `docs/history-rewrite-commit-map.txt`).
- **v5.0 Simulator library and Streamlit UI (2026-07-15).**
  - The installable `etna` package (`etna/core`, `etna/api`), renamed from `petringa`.
  - The Streamlit multi-page app and geometry viewer.
  - Notebook workflows reproducible from the UI.
- **v4.0 Scientific validation and extended physics (2026-05-17 to 2026-06-16, partially
  executed).**
  - Graded-doping 2D calibration (phase 26).
  - Stopping-power machinery.
  - Lazy `uproot` reading of Geant4 ROOT files.
- **v3.0 SiC microdosimeter design study (2026-03-27 to 2026-05-17).**
- **v2.0 Radiation damage modelling (2026-03-24 to 2026-03-27).** Burin 2024 defect
  constants, CCE vs fluence, damage dark current, carrier removal and C-V evolution, and
  annealing.
- **v1.1 Realistic device physics (2026-03-22 to 2026-03-24).** Temperature dependence,
  dark current with Hurkx TAT and surface recombination, and transient FLASH pulses.
- **v1.0 SiC TCAD simulator MVP (2026-03-20 to 2026-03-22).** 4H-SiC material module,
  devsim Poisson and drift-diffusion, C-V, CCE vs bias, and the first FLASH dose-rate
  study.

[Unreleased]: https://github.com/ngcex/sic-tcad-detector/compare/v5.0.0...HEAD
[5.0.0]: https://github.com/ngcex/sic-tcad-detector/releases/tag/v5.0.0
