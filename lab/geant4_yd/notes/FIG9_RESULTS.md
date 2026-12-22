# Geant4 y_F, y_D against depth vs Petringa 2025 Fig. 9: results (2026-12-23)

    uv run --extra geant4 python lab/geant4_yd/fig9/compare.py --save DIR

Protocol and gates: `FIG9_PROTOCOL.md`, committed before the runs (4ab9e71) and not changed.
Full tables: `fig9_compare.out` (Geant4 11.5, Apple M4, 65 CPU-min for the depths).

## Verdicts: every gate fails

| Gate | 30 MeV | 70 MeV | 150 MeV |
| ---- | ------ | ------ | ------- |
| G0, 10 % distal depth: sim / printed (mm) | 11.92 / 11.2 FAIL | 41.09 / 39.7 FAIL | 162.1 / 156.4 FAIL |
| G1, y_D 3-38 keV/um: chi2 (limit 12.6) | 47.3 FAIL | 36.6 FAIL | 27.8 FAIL |
| G2, y_F 3-38 keV/um: chi2 (limit 12.6) | 46.2 FAIL | 46.5 FAIL | 34.4, no verdict |
| mean sim / paper, y_D | 0.77 | 0.69 | 0.86 |
| mean sim / paper, y_F | 0.77 | 0.70 | 1.11 |

The comparison does not validate y_F or y_D. It does not refute the Geant4 script either,
because G0 failed: the printed beam energy and the printed range do not belong together.

## Reading

- **Before the rise the 30 MeV points agree** (6.0 and 9.2 mm: y_D 4.05 and 3.99 against
  3.79 and 4.27; y_F 3.60 and 3.78 against 3.60 and 3.76), and y_D at 150 MeV at 142 and
  147 mm (5.3, 5.2 against 4.8, 4.7). This is a weak test: only 13 % (30 MeV, 6 mm) and 3-4 %
  (150 MeV) of the events pass the threshold there, so the threshold sets most of the value.
- **On the rise the simulation is 20-40 % low**, the sign of a simulated range too long.
- **The simulated range is right for the printed energies.** Its distal 80 % depth is within
  0.6 % of the NIST CSDA range (11.34 / 11.28, 39.75 / 39.55, 158.6 / 157.7 mm; this check
  was added after the runs). The printed 10 % ranges are shorter than the CSDA ranges
  of the printed energies for 30 and 150 MeV, which no positive range spread allows. Energy lost
  upstream (window, air, metal), or a "range" that is not at 10 %, would do it; the paper
  does not say.
- **Range-matched depths (secondary e, not a verdict)** bring the mean ratio to 1.14, 1.11,
  1.18 (y_D) and 1.08, 0.99 (y_F, 30 and 70 MeV): the deficit changes sign. So the depth
  scale alone is worth more than the whole disagreement, and Fig. 9 cannot test y on the
  rise to better than about 20 % without the true energy at the phantom.
- **The y scale does not explain it.** Chord 22.3 um gives 0.87, 0.76, 0.84 (y_D);
  edge-matched chords (29.9, 25.0, 25.4 um) 0.73, 0.72, 0.85. The simulated edge is at
  973 keV (ETNA's tables: 957), not the printed 848 keV.
- **Cutting at 848 keV** instead of 38 keV/um lowers y_D by up to 8 %: it removes real
  stopping protons.
- **y_F at 150 MeV:** at 142 and 147 mm the simulation (3.97, 3.88) is near the inset
  (3.77, 3.94), not the main panel (2.66, 2.92). A value below 3 cannot come from a spectrum
  cut at 3 keV/um. The next points are nearer the main panel, so this does not settle which
  panel is right.

## Untruncated y_D (all events >= 3 keV/um): not converged

30 MeV: 15.9 +- 8.4, 4.4 +- 0.2, 5.1 +- 0.3, 5.5 +- 0.1, 7.5 +- 0.1, 11.1 +- 0.1.
70 MeV: 5.6 +- 1.2, 5.8 +- 0.7, 5.3 +- 0.3, 5.6 +- 0.2, 6.8 +- 0.6, 8.7 +- 0.1.
150 MeV: 24 +- 9, 24 +- 7, 12 +- 4, 6.4 +- 0.7, 10.4 +- 2.4, 8.6 +- 0.1.
Few nuclear events decide these numbers and their errors are themselves unreliable
(`LOG.md`). The threshold raises them, because it removes most of the proton events.

## Deviations from the protocol

- Standard error of y_D: 2.7-2.8 % at the two shallow 150 MeV points and 2.2 % at the first
  30 MeV point, above the 2 % target (statistics fixed before the run, to limit the cost).
  The bars of the paper are 10 %.
- y_F is compared at the depth read from the y_D panel (differences <= 0.1 mm).

## What would settle it

From the authors: the energy at the water surface (or the measured depth-dose curves), what
"range" means in s2.3, the event lists or MCA spectra behind Fig. 9 with the keV and chord
used in each campaign, and how y_F was computed below the threshold.
