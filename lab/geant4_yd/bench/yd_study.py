"""y_D of 62 MeV protons in the default SiC SV: hadronic models, statistics, cutoff.

    uv run --extra geant4 python lab/geant4_yd/bench/yd_study.py            # ~40 CPU-min
    uv run --extra geant4 python lab/geant4_yd/bench/yd_study.py --quick    # smoke test

Geometry, beam and physics are those of scripts/geant4_microdosimeter.py; the deposits are
summed per event in memory instead of written to a file. Variants:

- full: the script as it is (delta rays tracked, limited steps);
- em:   the same without hadronic physics;
- fast: 1 mm production cut and no step limit, about 15 times cheaper, for the nuclear tail.
  Delta rays are deposited on the spot, which raises y_D: the shift is measured against
  "full" on the events <= 277 keV, where the statistics allow it, and subtracted.

l_bar = thickness (normal beam). "y_D <= c" drops (does not clip) the events above c keV.
"""

import argparse
import multiprocessing
import sys
import time
from pathlib import Path

import numpy as np

from etna.core.mc_response import lineal_moments

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts"))

T_UM = 10.0
EM_MAX_KEV = 277.0  # 10 y_F: twice the largest energy transfer to one electron, 139 keV
CUTOFFS_KEV = (EM_MAX_KEV, 1000.0, 2000.0, 3000.0, 5000.0, np.inf)
MODELS = ("QGSP_BIC", "QGSP_BERT", "INCLXX", "QBBC")


class EventSums(dict):
    """The ``writer`` of the script: deposit per event (keV), no file."""

    def writerow(self, row):
        self[row[0]] = self.get(row[0], 0.0) + float(row[4])


def run(job):
    """Per-event deposits of one Geant4 run (one per process) and its CPU time."""
    import geant4_microdosimeter as script
    import geant4_pybind as g4

    variant, model, seed, primaries = job

    class EmPhysics(g4.G4VModularPhysicsList):
        def __init__(self, _hadronic):
            super().__init__()
            self.RegisterPhysics(g4.G4EmStandardPhysics_option4())
            self.RegisterPhysics(g4.G4StepLimiterPhysics())

    script.HADRONIC.update(
        INCLXX=g4.G4HadronPhysicsINCLXX, QBBC=g4.G4HadronInelasticQBBC
    )
    if variant == "em":
        script.Physics = EmPhysics
    if variant == "fast":
        script.CUT_FRACTION = 1000.0 / T_UM
        script.STEP_FRACTION = 1e6
    args = argparse.Namespace(
        particle="proton",
        energy_MeV=62.0,
        events=primaries,
        sv_width_um=100.0,
        sv_thickness_um=T_UM,
        surround_um=100.0,
        hadronic=model,
        seed=seed,
    )
    sums = EventSums()
    start = time.process_time()
    script.simulate(args, sums)
    return np.array(list(sums.values())), time.process_time() - start


def y_d(edep, cutoff):
    """(y_D, standard error) of the events <= cutoff."""
    m = lineal_moments(edep[edep <= cutoff], T_UM)
    return np.array([m["y_D"], m["se_y_D"]])


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--quick", action="store_true", help="1/500 of the primaries")
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()

    scale = 500 if args.quick else 1
    groups = {("full", "QGSP_BIC"): (4, 500_000), ("em", "none"): (2, 500_000)}
    groups |= {("fast", model): (10, 5_000_000) for model in MODELS}
    jobs = [
        (*group, 1000 * (i + 1) + k, primaries // scale)
        for i, (group, (seeds, primaries)) in enumerate(groups.items())
        for k in range(seeds)
    ]
    context = multiprocessing.get_context("spawn")
    with context.Pool(args.workers, maxtasksperchild=1) as pool:
        results = pool.map(run, jobs, chunksize=1)

    pooled = {}
    print("\nPer run group (keV/um; +- is the delta-method standard error)")
    for group in groups:
        runs = [(j, *r) for j, r in zip(jobs, results, strict=True) if j[:2] == group]
        edep = pooled[group] = np.concatenate([e for _, e, _ in runs])
        primaries = sum(j[3] for j, _, _ in runs)
        m = lineal_moments(edep, T_UM)
        seeds = [y_d(e, np.inf)[0] for _, e, _ in runs]
        print(
            f"{' '.join(group)}: {primaries:.2g} primaries, {edep.size} SV events, "
            f"{sum(cpu for *_, cpu in runs):.0f} CPU-s\n"
            f"  y_F {m['y_F']:.4f} +- {m['se_y_F']:.4f}, "
            f"deposit per primary {edep.sum() / primaries:.4f} keV\n"
            f"  y_D per seed {' '.join(f'{v:.2f}' for v in seeds)} "
            f"(SD {np.std(seeds, ddof=1):.2f}); largest event {edep.max() / 1e3:.1f} MeV, "
            f"{np.sum(edep > EM_MAX_KEV)} above {EM_MAX_KEV:g} keV"
        )
        for c in CUTOFFS_KEV:
            value, se = y_d(edep, c)
            print(f"  y_D <= {c:g} keV: {value:.3f} +- {se:.3f}")

    full, fast = (y_d(pooled[v, "QGSP_BIC"], EM_MAX_KEV) for v in ("full", "fast"))
    shift, se_shift = fast[0] - full[0], np.hypot(fast[1], full[1])
    print(
        f"\nfast - full on events <= {EM_MAX_KEV:g} keV: {shift:.3f} +- {se_shift:.3f}"
    )
    print("Fast minus this shift:")
    for model in MODELS:
        cells = []
        for c in CUTOFFS_KEV:
            value, se = y_d(pooled["fast", model], c)
            cells.append(f"<={c:g}: {value - shift:.2f}+-{np.hypot(se, se_shift):.2f}")
        print(f"  {model:9s} " + "  ".join(cells))


if __name__ == "__main__":
    main()
