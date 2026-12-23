# Package and substrate of the photon dosimeter (2026-12-23)

Question: how much do the substrate, epoxy window and support change the SiC/water dose
ratio, and can they explain the 92.5 nC/Gy of EF-PHOTONS-SENSITIVITY?

- Script: `scripts/geant4_dosimeter_response.py --particle gamma --hadronic none
  --events 4000000 --spectrum MVfile --depth-mm D --seed N [--window-mm 1
  --substrate-um 350 --holder-mm 1]`. Jobs (MV, depth mm, tag, seed, extra options):
  `../jobs.txt`; outputs and CPU times, one row per job: `../runs.csv`; numbers: `python ../an.py ..`,
  saved in `analysis.out`.
- Spectra: Mohan 6/10/15 MV from EGSnrc (`HEN_HOUSE/spectra/egsnrc/mohan*.spectrum`),
  bin midpoints. Generic, not this linac's, not committed (EGSnrc licence).
- Assumed: 350 um substrate, 1 mm epoxy at 1.2 g/cm3 (tag e18: 1.8), 1 mm Al behind the
  substrate. The paper prints only the ~1 mm window. Layers are as wide as the phantom.
- Result: packaged/bare 1.150 +- 0.006 at 6 MV 50 mm, 1.209 at 2 mm. The epi reads
  13.4 nC/Gy bare and 15.4 packaged against 92.5: the package does not explain the gap.
  The substrate receives 35.5x the epi energy (upper bound on its share of the charge,
  not a collection depth).
- Not validated: 2 mm / 15 mm is 1.061 (paper about 1.02) with the water dose changing by
  27 %/mm there; 15 MV / 6 MV is 0.974 (paper within 1-2 %).
