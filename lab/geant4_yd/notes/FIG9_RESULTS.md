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

Nothing here validates y_F or y_D of the script. The causes differ by beam, and at 150 MeV
the disagreement on the rise is not explained.

## Reading

Depths of the simulation against three things in the paper (mm). The Fig. 7 column is the
paper's own Geant4 dose curve, read from the figure (+-1 px = 0.03, 0.09, 0.38 mm); it and
the NIST check were **added after the runs** and change no verdict.

| Beam | sim 80 % / 10 % | Fig. 7 curve 80 % / 10 % | printed 10 % | NIST CSDA |
| ---- | --------------- | ------------------------ | ------------ | --------- |
| 30 | 11.34 / 11.92 | 10.90 / 11.46 | 11.2 | 11.28 |
| 70 | 39.75 / 41.09 | 39.27 / 40.64 | 39.7 | 39.55 |
| 150 | 158.6 / 162.1 | 158.0 / 162.6 | 156.4 | 157.70 |

- **The printed ranges are not those of the paper's own curves** at 70 and 150 MeV (0.9 and
  6 mm short), so there G0 fails mostly on the paper's side. At 30 MeV the measured film
  points lie about 0.3 mm shallower than the paper's curve and agree with the printed 11.2.
- **At 30 and 70 MeV a depth offset of about 0.45 mm is real**: the paper's Geant4 curve
  stops that much before ours, for the same printed energies. Something upstream (air,
  window, detector layers) that is not printed would do it. At 150 MeV there is no offset
  within the read-off.
- **30 MeV.** Before the rise the points agree (6.0 and 9.2 mm: y_D 4.05, 3.99 / 3.79, 4.27;
  y_F 3.60, 3.78 / 3.60, 3.76). On the rise the simulation is 29-39 % low in y_D; the three
  deepest points would need 0.46-0.48 mm of extra water, the offset found above. So the
  depth can explain them (post-hoc; the point at 9.94 mm needs 0.68).
- **70 MeV.** Low everywhere in y_D, by 25 % already at the first point, on the plateau
  (3.87 / 5.19), where a depth shift hardly helps (4.04 when range-matched): unexplained.
  At the depths of Fig. 7 instead of Fig. 9 (0.7 mm deeper) the mean ratio is 0.87 for y_D
  and 0.82 for y_F: part of the rise is depth, not all is accounted for.
- **150 MeV.** The first two y_D points agree (5.3, 5.2 / 4.8, 4.7); the last four are 19-32 %
  low, and no depth offset supports a shift: **unexplained**. At the last point the
  simulation (y_F 5.90, y_D 8.53) is instead close to the moments of the measured "distal"
  spectrum of Fig. 8 (6.15, 8.98), while Fig. 9 gives 7.14, 11.40. This assumes that "distal"
  is the last point, and it does not hold elsewhere: 30 distal is 8.66, 11.08 against
  14.4, 16.7, and 70 proximal 3.59, 3.87 against 5.7, 6.5.
- **The agreement before the rise is a weak test.** Only 13 % (30 MeV, 6 mm) and 3-4 %
  (150 MeV) of the events pass the threshold there: the threshold sets most of the value.
- **Range-matched depths (secondary e)** use the printed ranges, as the protocol says: mean
  1.14, 1.11, 1.18 (y_D), 1.08, 0.99 (y_F, 30 and 70). Since those ranges are contradicted by
  Fig. 7, this is not an explanation; at 150 MeV it is unphysical (5.7 mm; 8.4 against 5.4 at
  152.5 mm), and the mean hides it.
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

From the authors: what lies between the beam exit and the SV; which depths are right at
70 MeV (Fig. 7 or Fig. 9); what "range" means in s2.3; the event lists or MCA spectra behind
Fig. 9, with the keV scale and chord of each campaign; how y_F was computed below the
threshold.
