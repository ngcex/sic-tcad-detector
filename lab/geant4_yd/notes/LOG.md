# y_D of 62 MeV protons in the SiC SV with Geant4 (2026-12-22)

    uv run --extra geant4 python lab/geant4_yd/bench/yd_study.py

Output: `yd_study.out` (Apple M4, 8 processes: 5.6 min, 40 CPU-min; no event files).
100 x 100 x 10 um SV, 100 um SiC surround, l_bar = t, 5e7 primaries per hadronic model in
the fast variant. The variants are described in the script; conclusions are in
`docs/USAGE.md` section 6. Notes that are not there:

- **Correction of the fast variant.** On the events <= 277 keV fast - full is 0.258 +-
  0.008 keV/um (BIC, 2e6 full primaries), and the deposit per primary agrees (3.138 vs
  3.148 +- 0.009 keV), so the shift is an offset of the sum of squares and is subtracted at
  every cutoff. That the events above 277 keV do not depend on the production cut is an
  assumption. The direct check is weak: full gives 4.25 +- 0.22 at <= 3 MeV and 7.6 +- 1.9
  in all, against 4.13 and 7.59 corrected.
- **y_F.** Do not take it from the fast variant (2.824): without tracked delta rays the
  events made only of a delta ray are missing. Full gives 2.775 +- 0.008.
- **QBBC is not a fourth model.** For 62 MeV protons Geant4's process table (hadronic
  verbose 1) lists the Binary cascade in QBBC as in QGSP_BIC; only the inelastic cross
  sections differ (protonParticleXS, not BarashenkovGlauberGribov). Bertini (QGSP_BERT) and
  INCL++ (INCLXX) are different models. Elastic scattering is the same in all.
- **Scatter.** One seed of 5e6 primaries gives 5.6 to 10.4 (SD 1.0-1.5).
