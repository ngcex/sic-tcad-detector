# ETNA benchmark run

Generated 2026-12-23T02:26:12+0100 in 16.74 s; etna 5.0.0, numba 0.68.0, devsim 2.10.0, Python 3.13.18, macOS-27.3-arm64-arm-64bit-Mach-O; uv.lock sha256 b855101a889ff9e1. Failed gates: 0.

E = S/D - 1 (rel) or S - D (abs). For VERIFIED / CROSS-CHECKED the gate is \|E\| <= tol; for CALIBRATED / VALIDATED / EXPECTED-FAIL E is reported and the gate is only a regression guard \|E - E_golden\| <= tol (benchmarks/runner.py).

| id | status | quantity | S (code) | D (reference) | u_D | E | metric | tol | verdict | s |
|---|---|---|---|---|---|---|---|---|---|---|
| AN-W-UNIFORM | VERIFIED | small-signal depletion width eps*A/C at -40 V, uniform 1e15, 30 um (um) | 6.785088889 | 6.785066321 | - | +3.326e-06 | rel | 1.0e-03 | ok | 0.254 |
| AN-MS-ND | VERIFIED | N_D from the Mott-Schottky 1/C^2 slope (-5..-40 V), uniform 1e15 (cm^-3) | 9.984299395e+14 | 1e+15 | - | -1.570e-03 | rel | 5.0e-03 | ok | 0.0 |
| AN-VFD-KNEE | VERIFIED | full-depletion voltage of a uniform 1e14, 10 um epi (no n+) (V) | 6.55451601 | 6.477931402 | - | +1.182e-02 | rel | 3.0e-02 | ok | 0.007 |
| AN-MCINTYRE-AB | VERIFIED | multiplication M(x) for alpha = beta, alpha W = 0.5, constant field | 2 | 2 | - | +1.554e-15 | rel | 1.0e-12 | ok | 0.007 |
| AN-MCINTYRE-N | VERIFIED | electron multiplication M_n, only electrons ionize, alpha W = 0.5 | 1.648721271 | 1.648721271 | - | -4.441e-16 | rel | 1.0e-12 | ok | 0.0 |
| AN-BD-UNIFORM | VERIFIED | avalanche breakdown voltage, p+/1e12/n+ (nearly constant field), alpha = beta = a exp(-b/E) (V) | 1878.104624 | 1873.508788 | - | +2.453e-03 | rel | 3.0e-02 | ok | 0.02 |
| AN-HECHT | VERIFIED | two-carrier depth-averaged Hecht CCE, tau 2 ps, 50 V, 10 um | 0.09375612106 | 0.09375612064 | - | +4.444e-09 | rel | 1.0e-06 | ok | 0.0 |
| AN-PULSE-HECHT | VERIFIED | pulse-mode CCE, constant tau_n and tau_p, uniform field (10 um, 100 V), generation at x0 = 0.3 L | 0.5062299489 | 0.5064012255 | - | -1.713e-04 | abs | 2.0e-03 | ok | 0.011 |
| AN-SCHOTTKY-TE | VERIFIED | thermionic emission current density of a 0.9 eV Schottky anode at -40 V, uniform 1e15, 10 um (batched engine) (A/cm^2) | 9.675383431e-09 | 9.675425755e-09 | - | -4.374e-06 | rel | 5.0e-03 | ok | 0.005 |
| AN-SCHOTTKY-TE-DEVSIM | VERIFIED | as AN-SCHOTTKY-TE, devsim (A/cm^2) | 9.675383431e-09 | 9.675425755e-09 | - | -4.374e-06 | rel | 5.0e-03 | ok | 0.068 |
| AN-SCHOTTKY-TFE | VERIFIED | opt-in thermionic-field emission current density, 1.32 eV, 1 MV/cm, 300 K (A/cm^2) | 4.94201496e-12 | 4.922425155e-12 | - | +3.980e-03 | rel | 5.0e-02 | ok | 0.026 |
| AN-SRH-GEN | VERIFIED | midgap SRH generation current density at -40 V, p+/1e15/10 um, n_i inflated to 1e8 (A/cm^2) | 4.766872428e-09 | 4.73430317e-09 | - | +6.879e-03 | rel | 3.0e-02 | ok | 0.003 |
| AN-BOHR-VAR | VERIFIED | energy-loss variance, 5.486 MeV alpha, 2 um SiC (kappa ~ 22), 50k events, seed 2 (keV^2) | 209.3788841 | 201.2347679 | - | +4.047e-02 | rel | 2.0e-01 | ok | 0.013 |
| AN-MEAN-DEP | VERIFIED | mean energy deposit, same sample as AN-BOHR-VAR (keV) | 411.0346894 | 410.8003483 | - | +5.705e-04 | rel | 2.0e-03 | ok | 0.0 |
| AN-VAVILOV | VERIFIED | second cumulant of the Vavilov density, kappa 0.5, beta^2 0.3 | 0.4249999982 | 0.425 | - | -4.197e-09 | rel | 1.0e-05 | ok | 0.583 |
| AN-FV2D-ORDER | VERIFIED | observed order of accuracy, fv2d (r, z) coaxial Laplace on uniform r meshes 41 -> 81 | 1.988162599 | 2 | - | -1.184e-02 | abs | 2.0e-01 | ok | 0.009 |
| CC-CV-DEVSIM | CROSS-CHECKED | max \|C_engine/C_devsim - 1\|, default stack, 0..-20 V (2.5 V lattice) | 1.00000004 | 1 | - | +3.955e-08 | rel | 1.0e-06 | ok | 0.773 |
| CC-CCE-DEVSIM | CROSS-CHECKED | max \|CCE_engine - CCE_devsim\|, default stack, -10..-40 V, alpha | 3.219646771e-15 | 0 | - | +3.220e-15 | abs | 1.0e-05 | ok | 0.17 |
| CC-DARK-DEVSIM | CROSS-CHECKED | max \|I_engine/I_devsim - 1\|, default stack dark current 0..-100 V | 1 | 1 | - | +2.043e-14 | rel | 1.0e-09 | ok | 0.124 |
| CC-E2D-PSI | CROSS-CHECKED | max \|psi_engine2d - psi_devsim\|, 2D default stack, half width 25 um, -20 V (V) | 3.552713679e-15 | 0 | - | +3.553e-15 | abs | 1.0e-06 | ok | 0.801 |
| CC-FV2D-MESA | CROSS-CHECKED | max \|dCCE\| fv2d vs stored devsim, mesa (ALT_STACK, legacy depth mesh), 50 V, 9-point scan | 5.551115123e-16 | 0 | - | +5.551e-16 | abs | 1.0e-10 | ok | 0.088 |
| CC-FV2D-E2D | CROSS-CHECKED | max \|dCCE\| fv2d vs engine2d, default n+ diode, hw 25 um, 20 V | 4.884981308e-15 | 0 | - | +4.885e-15 | abs | 1.0e-09 | ok | 0.211 |
| CC-AVAL-MCINTYRE | CROSS-CHECKED | (1 - 1/gain_DD) / (1 - 1/M_McIntyre), default dosimeter at 0.99 V_BD (M ~ 34) | 1.000004345 | 1 | - | +4.345e-06 | rel | 1.0e-04 | ok | 0.044 |
| CC-CSDA-P62 | CROSS-CHECKED | CSDA range of 62 MeV protons in Si (g/cm^2) | 4.180146232 | 4.180319748 | - | -4.151e-05 | rel | 2.0e-03 | ok | 0.004 |
| CC-CSDA-A55 | CROSS-CHECKED | CSDA range of 5.5 MeV alphas in Si (g/cm^2) | 0.006488944857 | 0.006487 | - | +2.998e-04 | rel | 2.0e-03 | ok | 0.003 |
| CC-KAPPA-62 | CROSS-CHECKED | SiC -> water linear LET ratio kappa at 62 MeV (protons) | 0.3783939201 | 0.3783939343 | - | -3.772e-08 | rel | 1.0e-06 | ok | 0.0 |
| CC-CV-DEVSIM-DEEP | CROSS-CHECKED | max \|C_engine/C_devsim - 1\|, default stack, 0..-100 V (5 V lattice, 21 points) | 1.000000009 | 1 | - | +8.952e-09 | rel | 1.0e-06 | ok | 3.438 |
| CC-FV2D-GUARD-RING | CROSS-CHECKED | max \|dCCE\| fv2d vs stored devsim, guard ring (ALT_STACK, legacy mesh), 10 V, 11-point anode scan | 1.221245327e-15 | 0 | - | +1.221e-15 | abs | 1.0e-10 | ok | 0.933 |
| CA-PHOTONS-PLATEAU | CALIBRATED | rms residual of eps*A/C vs the digitised Photons Fig. 4b plateau (-5..-59 V, 208 points) (um) | 0.01326429418 | 0 | 0.02 | +1.326e-02 | abs | 2.0e-03 | ok (regression) | 0.027 |
| CA-W-LABEL-0 | CALIBRATED | eps*A/C at 0 V vs the printed Fig. 4b label (um) | 1.654728937 | 1.68 | 0.005 | -1.504e-02 | rel | 5.0e-04 | ok (regression) | 0.178 |
| CA-W-LABEL-10 | CALIBRATED | eps*A/C at -10 V vs the printed Fig. 4b label (um) | 9.518525845 | 9.52 | 0.005 | -1.548e-04 | rel | 5.0e-04 | ok (regression) | 0.0 |
| CA-W-LABEL-30 | CALIBRATED | eps*A/C at -30 V vs the printed Fig. 4b label (um) | 9.750289578 | 9.73 | 0.005 | +2.085e-03 | rel | 5.0e-04 | ok (regression) | 0.0 |
| CA-DARK-60 | CALIBRATED | dark current at -60 V, 300 K, 4 mm2, default stack (A) | 1.799940327e-11 | 1.8e-11 | - | -3.315e-05 | rel | 1.0e-04 | ok (regression) | 0.004 |
| CA-RADMANOVAC-ONSEMI | CALIBRATED | C-V removal slope g (per p/cm2) at fixed width 10-40 um, onsemi 50 um 4e13, 252.7 MeV protons | 4.856683636 | 5.6 | 0.81 | -1.327e-01 | rel | 5.0e-03 | ok (regression) | 0.863 |
| CA-HATAKEYAMA-1E17 | CALIBRATED | avalanche V_BD, p+/10 um/n+ at N_D 1e17, hatakeyama2004 set (V) | 312.8979445 | 307.47 | - | +1.765e-02 | rel | 1.0e-03 | ok (regression) | 0.025 |
| CA-BRUZZI-W40-MATCHED | CALIBRATED | eps*A/C at the paper's -40 V band bending (V_bi matched), Bruzzi diode configuration (um) | 4.242024744 | 4.2 | 0.05 | +1.001e-02 | rel | 1.0e-03 | ok (regression) | 0.012 |
| CA-BRUZZI-W40-RAW | CALIBRATED | eps*A/C at -40 V (no V_bi matching), Bruzzi diode configuration (um) | 4.330311584 | 4.2 | 0.05 | +3.103e-02 | rel | 1.0e-03 | ok (regression) | 0.012 |
| CA-TILTED-TAU-SCALE | CALIBRATED | plasma-lifetime scale tau_scale fitted to the Micro Fig. 4b -20..-50 V tail (2.5D tilted track) | 0.039 | - | - | - | abs | 0.0e+00 | recorded (lab LOG, not re-run) | 0.0 |
| VA-NIWA-3E16 | VALIDATED | avalanche V_BD, p+/10 um/n+ at N_D 3e16, niwa2015 set (opt-in) (V) | 753.6601037 | 805.56 | - | -6.443e-02 | rel | 1.0e-03 | ok (regression) | 0.023 |
| VA-NIWA-1E17 | VALIDATED | avalanche V_BD at N_D 1e17, niwa2015 set (opt-in) (V) | 323.5702071 | 307.47 | - | +5.236e-02 | rel | 1.0e-03 | ok (regression) | 0.022 |
| VA-SIC-STOPPING-HE | VALIDATED | electronic stopping of SiC for 4He, 0.060-2.42 MeV: rms of (ETNA / measured - 1) / stated error, 54 points | 0.5817414827 | 0 | 1 | +5.817e-01 | abs | 1.0e-03 | ok (regression) | 0.0 |
| VA-SIC-STOPPING-H | VALIDATED | electronic stopping of SiC for protons, 0.035-0.26 MeV: rms of (ETNA / measured - 1) / stated error, 9 points | 0.8919651218 | 0 | 1 | +8.920e-01 | abs | 1.0e-03 | ok (regression) | 0.0 |
| VA-MZ-NO-COLLAPSE | VALIDATED | FLASH pulse, 21 Gy in 4 us, S4.5-10 at 80 V: charge with the paper's readout / charge with an ideal bias source | 0.9999998375 | 1 | - | -1.625e-07 | abs | 1.0e-04 | ok (regression) | 3.416 |
| EF-PHOTONS-KNEE | EXPECTED-FAIL | rms residual of eps*A/C vs the 13 digitised knee markers (-3.25..-0.25 V) (um) | 0.2365055985 | 0 | 0.03 | +2.365e-01 | abs | 1.0e-02 | ok (regression) | 0.002 |
| EF-TILTED-ALPHA-RMS | EXPECTED-FAIL | rms shape residual, microdosimeter tilted-alpha CCE(V) normalised at -50 V vs Micro Fig. 4b (7 points) | 0.03538439679 | 0 | 0.0005 | +3.538e-02 | abs | 2.0e-03 | ok (regression) | 0.03 |
| EF-TILTED-ALPHA-0V | EXPECTED-FAIL | normalised tilted-alpha CCE at 0 V | 0.9927941046 | 0.9083 | 0.0005 | +8.449e-02 | abs | 3.0e-03 | ok (regression) | 0.0 |
| EF-TILTED-TRACK-ALL7 | EXPECTED-FAIL | chi2 of the best single tau_scale over all 7 Micro Fig. 4b points (2.5D tilted track) | 371 | 0 | - | +3.710e+02 | abs | 0.0e+00 | recorded (lab LOG, not re-run) | 0.0 |
| EF-PETRINGA-FIG9-YD | EXPECTED-FAIL | chi2 of truncated y_D (3-38 keV/um) against depth in water, SiC microdosimeter, 34.3 / 68.8 / 150 MeV protons, 18 points | 111.7 | 0 | - | +1.117e+02 | abs | 0.0e+00 | recorded (lab LOG, not re-run) | 0.0 |
| EF-GSPONER-PULSE-ALPHA-1E15 | EXPECTED-FAIL | pulse-mode alpha CCE at 1e15 neq, -1000 V, Gsponer diode (50 um, uniform 1.5e14), calibrated kinetic traps | 0.3377905619 | 0.83 | 0.03 | -4.922e-01 | abs | 1.0e-02 | ok (regression) | 0.559 |
| EF-GAGGL-PULSE-ALPHA-5E14 | EXPECTED-FAIL | pulse-mode alpha CCE at 5e14 neq, -1100 V, same CNM diodes read with a fast amplifier, calibrated kinetic traps | 0.452930159 | 0.64 | 0.11 | -1.871e-01 | abs | 1.0e-02 | ok (regression) | 2.059 |
| EF-GAGGL-PULSE-ALPHA-1E15 | EXPECTED-FAIL | as EF-GAGGL-PULSE-ALPHA-5E14, at 1e15 neq | 0.3000992325 | 0.51 | 0.1 | -2.099e-01 | abs | 1.0e-02 | ok (regression) | 0.0 |
| EF-DENAPOLI-LOSS-729 | EXPECTED-FAIL | relative alpha-CCE loss at 7.29e14 n/cm2 (14 MeV neutrons), 20 um uniform 1e14, -300 V, default damage model | 0.01916313472 | 0.225 | - | -9.148e-01 | rel | 2.0e-02 | ok (regression) | 0.1 |
| EF-DENAPOLI-LOSS-131 | EXPECTED-FAIL | relative alpha-CCE loss at 1.31e14 n/cm2 (14 MeV neutrons), same device and model | 0.003727673395 | 0.07 | - | -9.467e-01 | rel | 2.0e-02 | ok (regression) | 0.0 |
| EF-MZ-SENSITIVITY | EXPECTED-FAIL | charge per Gy to water, SiC p-i-n of 100 mm2 x 10 um at 200 V, 9 MeV electron pulses of 0.04-5.33 Gy in 4 us (uC/Gy) | 0.3395464209 | 0.364 | 0.008 | -6.718e-02 | rel | 1.0e-03 | ok (regression) | 0.853 |
| EF-MZ-ZERO-BIAS | EXPECTED-FAIL | charge at 0 V / charge at 80 V, SiC p-i-n of 4.5 mm2 x 10 um, 9 MeV electron pulses of 0.5-21 Gy in 4 us | 0.9890215462 | 0.917 | 0.041 | +7.202e-02 | abs | 2.0e-03 | ok (regression) | 0.939 |
| EF-PHOTONS-SENSITIVITY | EXPECTED-FAIL | charge per Gy to water of the 4 mm2 x 10 um dosimeter at -30 V, 6 MV photons, 5 cm of water (nC/Gy) | 14.80032778 | 92.5 | 0.46 | -8.400e-01 | rel | 1.0e-03 | ok (regression) | 0.003 |
