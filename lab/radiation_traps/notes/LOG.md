# Charged radiation traps beyond compensation: log

2026-10-21. Model: `etna/core/radiation_traps.py` (opt-in `DeviceConfig(radiation_traps=True)`).
Context: `.planning/CARRIER_REMOVAL_REVIEW.md` (the legacy model refuses Phi >= Phi_comp,
3.48e12 p/cm^2 at 62 MeV on the default stack).

Command: `uv run python lab/radiation_traps/bench/validate.py` (about 2.5 s).

## 1. Bulk, N_D 3.38e13 (trap_diagnostics)

| Phi_neq | n (cm^-3) | Ec-EF (eV) | rho proxy (Ohm cm) | N_eff depleted, steady state |
| ------- | --------- | ---------- | ------------------ | ---------------------------- |
| 0       | 3.383e13  | 0.339      | 1.9e2              | 3.38e13                      |
| 1e12    | 2.643e13  | 0.346      | 2.5e2              | 3.53e13                      |
| 4e12    | 4.226e12  | 0.393      | 1.6e3              | 3.96e13                      |
| 1e13    | 2.31e7    | 0.706      | 2.9e8              | 4.82e13                      |
| 1e14    | 13.9      | 1.077      | 4.7e14             | 1.77e14                      |
| 1e15    | 1.21      | 1.140      | 5.4e15             | 1.47e15                      |
| 1e16    | 0.12      | 1.200      | 5.5e16             | 1.44e16                      |

- Emission times at 300 K: Z1/2 0.040 s, EH4 1.8e3 s, EH6/7 2.1e14 s.
- Emergent removal (neutral region): 7.4 /neq, the sum of the acceptor rates.
- With the occupancy frozen at the neutral-bulk value, the depleted N_eff is about n, so
  about 0.

## 2. Default stack, -40 V, 62 MeV (kappa 1.942), CCE

| Phi_p | legacy   | traps    |
| ----- | -------- | -------- |
| 0     | 0.999845 | 0.999845 |
| 1e10  | 0.999838 | 0.999838 |
| 1e11  | 0.999777 | 0.999777 |
| 1e12  | 0.999247 | 0.999248 |
| 3e12  | 0.998347 | 0.998345 |
| 1e13  | NaN      | 0.996109 |
| 3e13  | NaN      | 0.991186 |
| 1e14  | NaN      | 0.972203 |
| 3e14  | NaN      | 0.746748 |
| 1e15  | NaN      | 0.354958 |
| 5e15  | NaN      | 0.152176 |

Bias dependence (traps) at 1e14 / 1e15 / 5e15 p/cm^2:

- -40 V: 0.972 / 0.355 / 0.152
- -100 V: 0.991 / 0.571 / 0.239
- -200 V: 0.995 / 0.872 / 0.340

## 3. Literature-shaped devices (qualitative; fluences in neq)

- Gsponer-like device (50 um, uniform 1.5e14), CCE at 1e13 / 1e14 / 1e15 / 1e16 neq:
  - -100 V: 0.996 / 0.976 / 0.359 / 0.103
  - -300 V: 0.998 / 0.992 / 0.698 / 0.179
  - -600 V: 0.999 / 0.995 / 0.969 / 0.259
  - Measured (arXiv:2310.02047): above 80 % at 1e15 neq.
- De Napoli-like device (20 um, uniform 1e14), CCE at 1.3e14 / 7.3e14:
  - -100 V: 0.972 / 0.436
  - -300 V: 0.992 / 0.893
  - Review numbers: 0.93 / 0.775. Bias and neq normalisation unknown.

## 4. Checks

- **Frozen-charge illuminated solve, engine vs devsim** (same NetDoping): CCE differences
  are 0 at 1e13, -9e-15 at 1e14 and 1.7e-10 at 1e15 p/cm^2.
- **Generation amplitude**, CCE at G = 1e16 / 1e18 / 1e20:
  - 1e14: 0.972181 / 0.972203 / 0.972220.
  - 1e15: 0.354958 / 0.354958 / 0.354943.
- **Robustness.** Default, T 250/350, tabulated and uniform 1e15 configurations were
  run over 16 fluences from 1e10 to 5e16 p/cm^2:
  - At -40 and -300 V: all points converge, except uniform 1e15 at 5e16 before the
    Gummel cap was raised to 3000.
  - At 0 and -1 V: at most one point per configuration fails (photoconductive DC proxy),
    and CCE is not monotonic there.
- **Dark Newton.** It needs a step clamp of 2 V_t (TRAP_CLAMP) and up to about 190
  iterations for the cold 0 -> 5 V step. With the legacy clamp of 20 V_t it does not
  converge at 1.9e15 neq.

## 7. Pulse mode vs Gsponer: diagnosis (2026-12-22)

`bench/gsponer_pulse_diagnosis.py` (about 1 min). Device 50 um, uniform 1.5e14, default
preset, `collection="pulse"` internals (1.2 us, ishikawa2025). Fluences 5e14 / 1e15 /
5e15 / 1e16 neq. Measured values read off arXiv:2310.02047 Figs. 3-5 (+-0.03), 1000 V:
alpha 0.93 / 0.85 / 0.40 / 0.19; uniform (62.4 MeV p, UV-TCT) 0.71 / 0.49 / 0.17 / 0.115;
uniform at 400 V 0.47 / 0.30 / 0.11 / 0.068. The alphas were measured in air at 8 mm:
4.765 MeV at the diode, range 15.0 um (section 8; a first run used an estimate of 4.7 MeV,
14.7 um: no value moved by more than 0.03).

- **Model state at 1e15, -1000 V.** Field 2.0e5 V/cm, uniform (EH6/7 stays filled and
  neutral, the acceptors are empty, the donors are removed). tau_n 62 ps, tau_p 1.4 ns.
  - Electron capture: EH4 1.60e10 /s, Z1 1.8e7, Z2 2.3e7, EH6/7 4e4.
  - Hole capture: EH6/7 7.1e8 /s, the rest below 1e5.
- **Model CCE at 1000 V.** Alpha (18.4 um) 0.52 / 0.37 / 0.18 / 0.12; alpha (15.0 um)
  0.49 / 0.34 / 0.16 / 0.11; uniform 0.69 / 0.56 / 0.25 / 0.15. Uniform at 400 V:
  0.66 / 0.52 / 0.22 / 0.12.
- **Lifetime map** (constant tau_n, tau_p from 3e-13 to 1e-7 s, 45 x 45). Largest alpha
  CCE among the pairs that give the measured uniform CCE within 0.03:
  - 15.0 um: 0.96 / 0.85 / 0.24 / 0.17. 18.4 um: 0.94 / 0.81 / 0.24 / 0.17.
  - At 1e15 the maximum sits at tau_n 1e-7 s, tau_p 1.8e-11 s (the corner of the map).
  - At 5e15 no pair reaches the measured 0.40.
- **Effective trapping fit**, 1/tau = beta Phi, eight points at 1000 V: beta_e 1.54e-6,
  beta_h 6.98e-6 cm2/s, rms 0.063. Alpha 0.87 / 0.77 / 0.36 / 0.20, uniform
  0.68 / 0.56 / 0.27 / 0.17; uniform at 400 V 0.64 / 0.52 / 0.25 / 0.15. The model's own
  values are beta_e 1.60e-5, beta_h 7.1e-7.
- **Occupancy variants** at 1000 V (alpha 15.0 um / uniform):
  - deep acceptor, kinetic: 0.46 / 0.32 / 0.19 / 0.16 and 0.70 / 0.60 / 0.41 / 0.32.
  - steady: 0.44 / 0.32 / 0.12 / 0.05 and 0.46 / 0.22 / 0.04 / 0.02 (field 2.2e4 V/cm at
    mid epi at 1e15: partial depletion).
  - literature, kinetic: 0.50 / 0.34 / 0.16 / 0.11 and 0.69 / 0.56 / 0.25 / 0.15.
  - tau_n stays 54-65 ps in all three.
- **Hypothesis (not a model).** Depleted width only, g = 1.43 /cm, no trapping:
  - 1000 V: W 38.6 / 27.3 / 12.2 / 8.6 um, W/L 0.77 / 0.55 / 0.24 / 0.17, alpha energy
    inside W 1.00 / 1.00 / 0.74 / 0.46 (measured alpha 0.93 / 0.85 / 0.40 / 0.19): the law
    follows the uniform data only and fails for alpha at 5e15 and above, by about 2x.
  - 400 V: W/L 0.49 / 0.35 / 0.16 / 0.11.
  - It needs the undepleted layer to act as a conductor within 1.2 us (resistivity
    above 1e14 Ohm cm and the flat 10 kHz C-V say it does not) and EH6/7 to be ionised
    (thermal emission time about 1e14 s). Unresolved.

Reading: the failure is not one wrong cross section. Uniform field plus linear trapping
cannot give the measured alpha-to-uniform ratio above 1e15 or the measured bias
dependence. The benchmark stays EXPECTED-FAIL; nothing was fitted.

## 8. Alpha energy at the Gsponer diode; Geant4 SiC stopping power (2026-12-22)

`bench/geant4_stopping.py` (about 10 s, `--extra geant4`; Geant4 11.5, option4, ICRU90
data on).

- **Geometry, from the paper** (arXiv:2310.02047, section 2.3, opened): source
  239Pu / 241Am / 244Cm; "All measurements were performed in air", "a constant
  source-detector distance of 8 mm". No source window or front-metal thickness given. In
  Fig. 3 the 1e15 reverse points around 1000 V do not separate the isotopes, and the text
  reports no isotope dependence in reverse bias.
- **Energy after 8 mm of dry air** (1.2048e-3 g/cm3), normal incidence, 2000 alphas each.
  ASTAR: CSDA ranges of dry air (matno 104) from the NIST form.

  | isotope | source (MeV) | Geant4, mean (sd) | ASTAR | range in SiC (um) | model CCE, 1e15, 1000 V |
  | ------- | ------------ | ----------------- | ----- | ----------------- | ----------------------- |
  | 239Pu   | 5.157        | 4.401 (0.027)     | 4.400 | 13.38             | 0.322                   |
  | 241Am   | 5.486        | 4.765 (0.027)     | 4.765 | 14.99             | 0.338                   |
  | 244Cm   | 5.805        | 5.116 (0.027)     | 5.115 | 16.62             | 0.354                   |

  The agreement checks the transport, not the data: `G4_AIR` has the ASTAR stopping power
  (within 0.05 %). Air built from its elements (0.5 % lower stopping) gives 4.769 MeV.
- **Benchmark.** EF-GSPONER-PULSE-ALPHA-1E15 now uses 241Am at 4.765 MeV: S 0.3709 ->
  0.3378, E -0.4591 -> -0.4922 (measured 0.83). The correction goes away from the data. The
  code stretches the 5.486 MeV Bragg curve to the shorter range; the curve computed at
  4.765 MeV gives 0.335. De Napoli (239Pu, another setup) is untouched.
- **SiC stopping power.** Geant4 11.5 has no G4_SILICON_CARBIDE. Its SiC is a Bragg sum of
  per-element parametrisations (equal to its own element-built Si + C to 2e-5 at low
  energy), so the comparison does not test additivity. Differences from the NIST Si + C sum
  come from the elemental data: table and reading in `docs/VV_REPORT.md` section 6.
  CSDA ranges from 1 keV: -1.4 % at 5.486 MeV, -1.6 % at 4.765 MeV.

## 9. Capture cross sections used by the trap presets (2026-12-22)

All values in cm^2. No parameter was changed. "Checked" means read in the paper's own
table on 2026-12-22; "repo" means recorded in the repository as read, not re-opened;
"not verified" means the primary source was not opened.

| Level (presets) | sigma_n | sigma_p | Source | Published spread | Status |
| --- | --- | --- | --- | --- | --- |
| Z1/2, single level (`burin_steady`, `burin_kinetic`, `RadiationDamageParams`) | 2e-14 | 3.5e-14 | Burin arXiv:2407.16710 Table I, cited there to Klein, PSS A 206 (2009) 2257 | sigma_n: Capan's values below, 2e-16 to 6.3e-15; sigma_p: none found | Burin table checked; Klein not verified |
| Z1(-/0) (`literature_kinetic`, `radmanovac_calibrated*`) | 2.95e-15 | 3.5e-14 | sigma_n from Capan's emission A (1); sigma_p from Burin | Capan arXiv:1812.06462 Table I: apparent 1.8e-15, direct capture > 1e-15 | A, E_a, sigma_n spread checked; sigma_p: Burin table checked, Klein not verified, applied to both levels by assumption |
| Z1(=/0) (same) | 4.39e-15 | 3.5e-14 | same | apparent 2.7e-15, direct > 1e-15 | same |
| Z2(-/0) (same) | 8.57e-16 | 3.5e-14 | same | apparent 5.25e-16, direct > 1e-15 | same |
| Z2(=/0) (same) | 1.02e-14 | 3.5e-14 | same | apparent 6.3e-15, direct 2e-16 (x exp(-0.03 eV / kT)) | same |
| EH4 (all presets, `RadiationDamageParams`) | 5e-13 | 5e-14 | Burin Table I, cited there to Alfieri et al., JAP 98 (2005) 043518 | sigma_n: 6e-14 for the Hazdra pair at 1.04 eV (`bench/mechanisms.py` M3a); sigma_p: none found | Burin table checked; Alfieri and Hazdra value not verified |
| EH6/7 (`burin_*`, `RadiationDamageParams`, legacy K_tau) | 1.4e-14 | 3.8e-14 | sigma_n: audit C-4 estimate, no primary source (Burin prints 9e-12); sigma_p: Burin Table I, cited there to Megherbi et al. (2018) and Zhang et al., JAP 93 (2003) 4708 | sigma_n: 6e-14 to 9e-12 across the entries of the next row and Burin; sigma_p: none found | Burin table checked (9e-12, 3.8e-14); primaries not verified |
| EH6/7 (`literature_kinetic`, `radmanovac_calibrated*`) | 1e-13 | 3.8e-14 | emission-consistent at 1.60 eV (`MECHANISMS.md` section 4); sigma_p: Burin | 6e-14 to 2e-13 emission-consistent; Hazdra SSP 242 (2016) 421: 3e-13 at 1.64 eV | repo (Hazdra); not a capture measurement |
| deep acceptor (`radmanovac_calibrated_deep_acceptor`) | 1e-14 | 1e-14 | assumed (`trap_presets.deep_acceptor_trap`) | unmeasured | not verified |

(1) The Z1/Z2 and 1e-13 EH6/7 numbers are EMISSION cross sections used also for capture
(detailed balance, one sigma per level). `arrhenius_sigma` converts Capan's A into this
code's v_th N_C prefactor, so sigma_n is about 1.6x Capan's apparent value. The largest
gap is Z2(=/0): 1.02e-14 used against 2e-16 (prefactor of the direct capture measurement,
lower still with its barrier).

`compute_single_defect_params` only derives an effective sigma from the
`RadiationDamageParams` rows. Lab-only trial levels (EH4 6e-14, EH5 5e-15 / 5e-14) are
in no preset.

## 10. Pulse mode vs Gaggl, the same diodes with a fast amplifier (2026-12-22)

Gaggl et al., arXiv:2210.08570, full text opened. Benchmarks EF-GAGGL-PULSE-ALPHA-5E14 /
-1E15; every number below but the sensitivities is in their `details`
(`uv run python -m benchmarks --only EF-GAGGL-PULSE-ALPHA-1E15 --out /tmp/b`).

- **From the paper.** 241Am behind 1.4 um of Au, 8.5 mm of air, passivation and metal
  included in GATE: most probable energy in the epi 3.83 MeV, penetration 12-17 um.
  Broad-band transimpedance amplifier, signals < 2 ns. CCE relative to the unirradiated
  diode. Table 1 holds the highest values: 1100 V, but 1000 V for the alphas at 5e15
  (breakdown of the readout board). The last row prints as 15 ± 3 and 18 ± 2 with a
  superscript 1 (text extraction gives "31" and "21"); no footnote text is printed.
- **Fixed before the run.** 3.83 MeV, range 11.02 um (our CSDA; shorter than the paper's
  12-17 um), 2 ns, those biases, gate = the stated error.

  | neq  | alpha measured | alpha model | UV-TCT measured | uniform model |
  | ---- | -------------- | ----------- | --------------- | ------------- |
  | 5e14 | 0.64 ± 0.11    | 0.453       | 0.63 ± 0.03     | 0.692         |
  | 1e15 | 0.51 ± 0.10    | 0.300       | 0.46 ± 0.03     | 0.559         |
  | 5e15 | 0.15 ± 0.03    | 0.135       | 0.18 ± 0.02     | 0.255         |

- **Result: fails** at 5e14 and 1e15; 5e15 is inside for alphas only. The alpha / uniform
  order is wrong at the first two, as in section 7.
- **Sensitivity.** Range 12 / 17 um: alpha 0.46 / 0.51, 0.31 / 0.36, 0.14 / 0.17: the
  verdict of each point is unchanged. 1.2 us instead of 2 ns: no change (< 2e-5).
  `integration_time_s` only weights trap re-emission; all the induced charge is counted.
- **Against Gsponer.** At 1e15 the two readouts give 0.51 (here) and 0.83. Gsponer et al.
  (section 3.2) attribute their higher values to the charge-sensitive amplifier. That the
  difference is late-arriving charge is a hypothesis; the model has no readout bandwidth
  and cannot test it.

## 11. Finite trap count in the alpha track: negative result (2026-12-22)

`bench/track_trap_filling.py` (about 15 s). Hypothesis without literature behind it: the
alpha column fills its EH4 traps, so alpha CCE exceeds the uniform one at low fluence.
Same dark field, traps and transport as section 7; each level's capture rate is reduced by
the filling that the time-integrated carrier density of one event produces. Nothing fitted.

**Verdict: fails both gates fixed in advance** (alpha >= uniform at 5e14 and 1e15; rms
<= 0.06 on the eight Gsponer points at 1000 V), judged on the diffusion width.

| 1000 V, alpha 15.0 um | 5e14 | 1e15 | 5e15 | 1e16 | rms, 8 points |
| --- | --- | --- | --- | --- | --- |
| measured alpha | 0.93 | 0.85 | 0.40 | 0.19 | |
| model uniform (measured 0.71 / 0.49 / 0.17 / 0.115) | 0.689 | 0.557 | 0.254 | 0.150 | |
| alpha, unlimited traps (section 7) | 0.488 | 0.338 | 0.161 | 0.114 | 0.258 |
| **alpha, finite traps, diffusion width (nominal)** | 0.717 | 0.540 | 0.235 | 0.171 | **0.151** |
| same, radial diffusion solved on (x, r) | 0.730 | 0.568 | 0.278 | 0.210 | 0.136 |
| width x 0.5 | 0.871 | 0.756 | 0.369 | 0.261 | 0.063 |
| width x 2 | 0.576 | 0.403 | 0.183 | 0.134 | 0.220 |
| ambipolar D for the whole transit | 0.891 | 0.790 | 0.385 | 0.252 | 0.053 |
| same, solved on (x, r) | 0.894 | 0.806 | 0.454 | 0.324 | 0.068 |
| same (Gaussian), with electron-hole coupling | 0.757 | 0.572 | 0.129 | 0.063 | 0.162 |
| Coulomb expansion (upper bound of the width) | 0.539 | 0.373 | 0.169 | 0.119 | 0.238 |
| nominal, with electron-hole coupling | 0.606 | 0.392 | 0.116 | 0.082 | 0.229 |

- **Orders of magnitude.** 6.1e5 pairs, 4.1e8 /cm; empty EH4 1.2e15 to 2.4e16 cm^-3. A
  column of radius 3.3 / 2.3 / 1.0 / 0.74 um holds as many EH4 as pairs. Electron width
  (sd per axis, 1e15): 0.44 / 0.95 / 1.33 um at 10 / 30 / 50 um depth. Filling is therefore
  not negligible: it raises alpha CCE by 0.23 / 0.20 / 0.07 / 0.06.
- **Ordering gate: marginal.** Missed by 0.017 at 1e15; met by the (x, r) solution and by a
  top-hat column. The (x, r) solution was added after the first run and does not set the
  verdict. **rms gate: missed clearly** in both; alpha stays 0.2-0.3 low up to 1e15.
  The 0.017 is below the figure-reading error (0.03), so the verdict rests on the rms gate.
- **Ambipolar D for the whole transit meets both gates numerically (rms 0.053).** It is
  not counted: the gates were tied to the nominal width in advance. It assumes electrons
  stay bound to the holes, but past the end of the track they are alone and spread faster.
  It is also not robust: 0.068 on (x, r); 0.162 with the upper-bound coupling loss.
- **Checks.** Infinite width returns `pulse_cce` (< 2e-4); zero width gives CCE 1. A 62.4
  MeV proton track in the same model moves the uniform values by < 0.004.
- **Assumed.** Frozen dark field (no plasma screening); sigma_n(EH4) 5e-13 (section 9, not
  verified); low-field Einstein D (1190 / 125 cm2/Vs) in irradiated material; 35 nm initial
  sd (10-200 nm: < 0.03); fresh traps for every alpha. "Coupling" (filled EH4 capture
  holes, emptied EH6/7 capture electrons) is an upper bound of that loss.

Reading: trap filling has the right sign and a relevant size, but at the nominal
(free-electron diffusion) width it does not reproduce the data. The mechanism is neither
confirmed nor excluded: plausible widths, ambipolar to Coulomb, span rms 0.053 to 0.238.
Deciding needs a coupled plasma transient with traps. The benchmarks stay EXPECTED-FAIL.
