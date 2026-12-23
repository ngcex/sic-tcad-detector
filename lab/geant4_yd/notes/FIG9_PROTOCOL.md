# Geant4 y_F, y_D against depth vs Petringa 2025 Fig. 9: protocol

Written and committed on 2026-12-22 BEFORE any Geant4 run of this comparison. Nothing
below is changed afterwards; results go to `FIG9_RESULTS.md`.

Paper: Petringa et al., Physica Medica 140 (2025) 105675 (`papers/ Microdosimetry.pdf`,
gitignored; title page checked). Digitised points: `data/validation/micro_fig9_yd_yf.csv`
(`fig9/digitise.py`), six depths per beam.

## What is validation and what is not

- Red circles, "Y SiC": **measured**. Comparing with them is validation, conditional on the
  paper's own chord (27 um of water), which itself comes from Geant4.
- Grey crosses, "LET total": **Geant4** (the paper's, 10.x). Agreement with them would be a
  code comparison, and LET is not lineal energy. Not digitised, not gated.
- The paper's chi2 (Table 1, p ~ 1) is not weighted by uncertainties: not used.

## Taken from the paper

| Item | Value | Where |
| ---- | ----- | ----- |
| Beam energy | 34.3 MeV sd 0.5 ("30"); 68.8 sd 0.6 ("70"); 150 sd 0.6 | s2.5 |
| Spot, divergence | sd 2 mm, sd 0.028 deg | s2.5 |
| Detector | 10 um epi, 5 x 5 mm2, 350 um SiC substrate | s2.1 |
| Chord | mean chord = water-equivalent 27.0 um (26.9-27.1, 30-150 MeV): y = eps_SiC / 27.0 um. This is also the SiC-to-water conversion: no other factor | s2.4, s2.5, Fig. 6b |
| Threshold | "cut-off around 3 keV/um", electronic noise | s3.1 |
| Proton edge | 848 keV, "38 keV/um in water" | s3.1 |
| Error bars | 10 % of the value at every readable point | Fig. 9 |
| Range in water (10 % distal) | 11.2, 39.7, 156.4 mm | s2.3 |
| Depths | those of Fig. 9 | |

## The paper is not consistent with itself

1. **y scale.** 848 keV / 27.0 um = 31.4, not 38 keV/um (38 needs 22.3 um). In the measured
   spectra of Fig. 8 the edge (half height) is at 32.5 keV/um at 30 MeV but at 39.0 (70) and
   38.3 (150). The same detector must have one edge energy, so the y scale differs by about
   20 % between the 30 MeV campaign and the others, twice the error bars.
2. **Edge energy.** With ETNA's tables (NIST, Bragg) a proton whose range is 10 um of SiC has
   957 keV, not 848 (range 8.4 um).
3. **y_F.** Moments of the Fig. 8 spectra (y_F, y_D) against Fig. 9 at what should be the same
   position: 30 distal 14.4, 16.7 / 12.9, 15.5; 70 proximal 5.7, 6.5 / 3.7, 5.2; 150 distal
   6.2, 9.0 / 7.1, 11.4; 150 proximal 4.8, 5.9 / 2.7, 4.8. Fig. 9 is not the moments of
   the plotted spectra, and how it was obtained is not said.
4. **y_F at 150 MeV.** The inset is about 1 keV/um above the main panel at all six points;
   three main-panel values are at or below the threshold plus their bar, two of them below
   3 keV/um, impossible for a spectrum cut at 3 keV/um.
5. **Depths at 70 MeV.** The crosses of Fig. 7 are 0.7 mm deeper than the points of Fig. 9
   (30 and 150 MeV agree within the read-off).

## Primary analysis (the only one that is gated)

`scripts/geant4_microdosimeter.py` with water up to the entrance face of the SV; SV 5 mm x
5 mm x 10 um, SiC on the sides and behind; QGSP_BIC + EM option4. eps = deposit per event.
y = eps / 27.0 um; keep 3 <= y <= 38 keV/um (81 keV to 1026 keV: above the 957 keV of
item 2, so no stopping proton is lost); y_F, y_D from the kept events
(`etna.core.mc_response.lineal_moments`). Target: standard error of y_D <= 2 %.

Assumptions, not adjusted afterwards:

- absorbers: material and air gaps are not printed; plain water, thickness = depth of Fig. 9;
- uniform 5 mm beam over the SV instead of the 2 mm Gaussian spot; no divergence (0.5 mrad,
  against tens of mrad of scattering in the water);
- 100 um of SiC behind the SV instead of 350 um;
- p+ (0.3-1 um) and metal (no thickness printed) left out: a few um of water, less than the
  read-off error of the depth;
- full charge collection, sharp threshold, no energy resolution, no pile-up (the paper
  admits a moderate pile-up at 30 MeV);
- QGSP_BIC and not the paper's QGSP_BIC_HP (neutrons below 20 MeV only).

## Gates

Per point, sigma^2 = bar^2 + read-off^2 + MC^2 + (dy/dz * dz)^2, with dy/dz from the
simulated points (np.gradient) and dz = 0.05, 0.35 (half of item 5), 0.3 mm.
chi2 = sum((sim - paper)^2 / sigma^2) over the 6 points; PASS if chi2 <= 12.6 (95 % for 6).

- **G0, range**: simulated 10 % distal depth in water within 2 % of the printed 11.2, 39.7,
  156.4 mm. If it fails, the points on the fall-off test the beam as much as y.
- **G1, y_D (3-38 keV/um)**: one verdict for each beam.
- **G2, y_F (3-38 keV/um)**: one verdict for 30 and one for 70 MeV. 150 MeV is reported
  without a verdict (item 4: the reference is ambiguous by up to 40 %).

A failed gate is reported as failed. Mean sim / paper is given next to every verdict.

## Secondary (reported, never gated, never promoted)

- (a) no threshold, y <= 38;
- (b) 3 keV/um to 848 keV;
- (c) chord 22.3 um (848 keV / 38 keV/um) for all;
- (d) edge-matched chord: half-height edge of the simulated distal spectrum (keV) / measured
  edge of Fig. 8 (32.5, 39.0, 38.3 keV/um);
- (e) range-matched depth: depth + (simulated - printed 10 % range);
- (f) untruncated y_D (all events >= 3 keV/um), with its standard error. **Not converged**:
  it needs about 5e7 primaries and depends on the hadronic model (`LOG.md`).
