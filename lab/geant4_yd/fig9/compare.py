"""Geant4 y_F and y_D of the SiC microdosimeter against depth, vs Petringa 2025 Fig. 9.

    uv run --extra geant4 python lab/geant4_yd/fig9/compare.py --save DIR   # ~70 CPU-min

Protocol, gates and the reading of the paper: ../notes/FIG9_PROTOCOL.md (written before the
first run). ``--save`` keeps the event deposits (keV per event) as .npy and reuses them.
"""

import argparse
import multiprocessing
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from etna.core.mc_response import lineal_moments
from etna.core.stopping_power import csda_range_cm

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))

BEAMS = {30: (34.3, 0.5), 70: (68.8, 0.6), 150: (150.0, 0.6)}  # MeV: mean, sd
PRINTED_R10 = {30: 11.2, 70: 39.7, 150: 156.4}  # mm
DEPTH_SIGMA = {30: 0.05, 70: 0.35, 150: 0.3}  # mm
PAPER_EDGE = {30: 32.5, 70: 39.0, 150: 38.3}  # keV/um, half height, Fig. 8
CHORD, Y_MIN, Y_MAX = 27.0, 3.0, 38.0  # um of water, keV/um
EDGE_KEV = 848.0
CHI2_95 = 12.592  # 6 points
EVENTS_PER_JOB = 50_000
# Primaries per depth, sized on a pilot of 1e4 for a standard error of about 2 % on y_D (at
# 142 mm only 2 % of the hits pass the threshold: there 1.2e6 is a cost limit). Shifted
# depths are secondary: SHIFTED for every one.
EVENTS = {
    30: (50_000,) * 6,
    70: (100_000,) * 6,
    150: (1_200_000, 1_000_000, 400_000, 300_000, 200_000, 200_000),
}
SHIFTED = 50_000


class EventSums(dict):
    """The ``writer`` of the script: deposit per event (keV), no file."""

    def writerow(self, row):
        self[row[0]] = self.get(row[0], 0.0) + float(row[4])


def run_point(job):
    """(deposits per event, CPU s) of one run at one depth (one Geant4 run per process)."""
    import geant4_microdosimeter as script

    beam, depth, events, seed = job
    energy, sigma = BEAMS[beam]
    args = argparse.Namespace(
        particle="proton",
        energy_MeV=energy,
        energy_sigma_MeV=sigma,
        events=events,
        sv_width_um=5000.0,
        sv_thickness_um=10.0,
        surround_um=100.0,
        water_mm=depth,
        hadronic="QGSP_BIC",
        seed=seed,
    )
    sums, start = EventSums(), time.process_time()
    script.simulate(args, sums)
    return np.array(list(sums.values())), time.process_time() - start


def run_range(job):
    """Depths (mm) of the dose maximum and of its distal 80 % and 10 %, pencil beam."""
    import geant4_microdosimeter as script
    import geant4_pybind as g4

    beam, events, seed = job
    energy, sigma = BEAMS[beam]
    length = 1.15 * PRINTED_R10[beam] * g4.mm
    bins = np.zeros(460)

    class Scorer(g4.G4VSensitiveDetector):
        def ProcessHits(self, step, history):
            z0 = step.GetPreStepPoint().GetPosition().z
            z1 = step.GetPostStepPoint().GetPosition().z
            z = z0 + (z1 - z0) * g4.G4UniformRand()
            i = min(int(z / length * bins.size), bins.size - 1)
            bins[i] += step.GetTotalEnergyDeposit()
            return True

    class Phantom(g4.G4VUserDetectorConstruction):
        def Construct(self):
            nist = g4.G4NistManager.Instance()
            vacuum, water = map(nist.FindOrBuildMaterial, ("G4_Galactic", "G4_WATER"))
            world = script.place("World", vacuum, length, 1.1 * length, None, 0)
            cube = script.place(
                "Cube", water, length / 2, length / 2, world, length / 2
            )
            self.cube = cube.GetLogicalVolume()
            self.limits = g4.G4UserLimits(length / bins.size)
            self.cube.SetUserLimits(self.limits)
            return world

        def ConstructSDandField(self):
            self.scorer = Scorer("Dose")
            g4.G4SDManager.GetSDMpointer().AddNewDetector(self.scorer)
            self.cube.SetSensitiveDetector(self.scorer)

    def actions():
        return script.beam_actions("proton", energy * g4.MeV, 0, -1 * g4.mm)

    run, _physics, users = script.initialize(Phantom(), "QGSP_BIC", actions, seed)
    users.beam.sigma = sigma * g4.MeV
    run.BeamOn(events)
    dose = np.convolve(bins, np.ones(3) / 3, mode="same")
    z = (np.arange(bins.size) + 0.5) * length / bins.size

    def distal(level):
        cut = level * dose.max()
        last = np.where(dose > cut)[0][-1]
        f = (dose[last] - cut) / (dose[last] - dose[last + 1])
        return z[last] + f * (z[1] - z[0])

    return z[dose.argmax()], distal(0.8), distal(0.1)


def moments(eps, chord=CHORD, low=Y_MIN, high=Y_MAX):
    y = eps / chord
    return lineal_moments(eps[(y >= low) & (y <= high)], chord)


def edge_keV(eps):
    """Half height of the y d(y) step at the proton edge, defined as for Fig. 8 (the
    plateau is at 24-30 keV/um there; here at 0.65-0.8 MeV)."""
    bins = np.geomspace(300.0, 1500.0, 81)
    dose, _ = np.histogram(eps, bins, weights=eps)
    mid = np.sqrt(bins[1:] * bins[:-1])
    plateau = dose[(mid > 650) & (mid < 800)].mean()
    return mid[(mid > 750) & (dose < plateau / 2)][0]


def simulate(events, workers, save):
    """{(beam, depth): deposits} from {(beam, depth): primaries}; cached in ``save``."""
    path = {k: save / f"b{k[0]}_z{k[1]:.2f}_n{n}.npy" for k, n in events.items()}
    todo = [k for k in events if not path[k].exists()]
    jobs = [
        (*k, min(events[k], EVENTS_PER_JOB), 1 + int(1000 * k[1]) * 100 + n)
        for k in todo
        for n in range(max(1, events[k] // EVENTS_PER_JOB))
    ]
    # Longest first; one Geant4 run per process.
    jobs.sort(key=lambda j: -j[1])
    context = multiprocessing.get_context("spawn")
    with context.Pool(workers, maxtasksperchild=1) as pool:
        results = pool.map(run_point, jobs, chunksize=1)
    for k in todo:
        mine = [r for j, r in zip(jobs, results, strict=True) if j[:2] == k]
        np.save(path[k], np.concatenate([eps for eps, _ in mine]))
    if todo:
        cpu = sum(c for _, c in results)
        print(f"{len(jobs)} runs, {cpu / 60:.1f} CPU-min", file=sys.stderr)
    return {k: np.load(p) for k, p in path.items()}


def ranges(events, workers, save):
    path = save / f"range_n{events}.npy"
    if not path.exists():
        context = multiprocessing.get_context("spawn")
        with context.Pool(workers, maxtasksperchild=1) as pool:
            jobs = [(beam, events, 11) for beam in BEAMS]
            np.save(path, pool.map(run_range, jobs, chunksize=1))
    return dict(zip(BEAMS, np.load(path), strict=True))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--quick", action="store_true", help="1/100 of the primaries")
    p.add_argument("--range-events", type=int, default=20_000)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    args.save.mkdir(parents=True, exist_ok=True)

    csv = ROOT / "data/validation/micro_fig9_yd_yf.csv"
    paper = pd.read_csv(csv, comment="#")
    found = ranges(args.range_events, args.workers, args.save)
    r10 = {beam: r[2] for beam, r in found.items()}
    print("G0, distal 10 % depth in water (mm)")
    for beam, printed in PRINTED_R10.items():
        off = r10[beam] / printed - 1
        verdict = "PASS" if abs(off) <= 0.02 else "FAIL"
        print(f"  {beam}: sim {r10[beam]:.2f}, printed {printed}, {off:+.1%} {verdict}")
        # Not in the protocol: is the simulated range itself right?
        csda = 10 * csda_range_cm("proton", "water", BEAMS[beam][0])
        peak, r80, _ = found[beam]
        print(
            f"      peak {peak:.2f}, distal 80 % {r80:.2f}, NIST CSDA range {csda:.2f}"
        )

    # The two quantities were read at depths that differ by < the read-off error: one run.
    depth = paper[paper["quantity"] == "y_D"].set_index(["nominal_MeV", "point"])
    depth = depth["depth_mm"]
    shift = {beam: r10[beam] - PRINTED_R10[beam] for beam in BEAMS}
    scale = 100 if args.quick else 1
    wanted = {
        (b, round(z + shift[b], 2)): SHIFTED // scale for (b, _), z in depth.items()
    }
    wanted |= {(b, z): EVENTS[b][n - 1] // scale for (b, n), z in depth.items()}
    events = simulate(wanted, args.workers, args.save)

    for beam in BEAMS:
        zs = depth[beam].to_numpy()
        eps = [events[beam, z] for z in zs]
        moved = [events[beam, round(z + shift[beam], 2)] for z in zs]
        edge = edge_keV(eps[-1])
        matched = edge / PAPER_EDGE[beam]
        print(
            f"\n{beam} MeV: simulated edge {edge:.0f} keV, "
            f"edge-matched chord {matched:.1f} um"
        )
        variants = {
            "primary": [moments(e) for e in eps],
            "a_nothr": [moments(e, low=0) for e in eps],
            "b_848": [moments(e, high=EDGE_KEV / CHORD) for e in eps],
            "c_22.3": [moments(e, chord=22.3) for e in eps],
            "d_edge": [moments(e, chord=matched) for e in eps],
            "e_range": [moments(e) for e in moved],
            "f_untrunc": [moments(e, high=np.inf) for e in eps],
        }
        kept = [m["n"] / e.size for m, e in zip(variants["primary"], eps)]
        print(
            "  events in the SV "
            + " ".join(f"{e.size}" for e in eps)
            + "; fraction kept "
            + " ".join(f"{k:.2f}" for k in kept)
        )
        for q in ("y_D", "y_F"):
            ref = paper[(paper["nominal_MeV"] == beam) & (paper["quantity"] == q)]
            y = ref["y_keV_um"].to_numpy()
            table = pd.DataFrame({"depth": zs, "paper": y})
            table["bar"] = ref["y_paper_bar"].to_numpy()
            for name, ms in variants.items():
                table[name] = [m[q] for m in ms]
            primary = variants["primary"]
            table["se"] = [m["se_" + q] for m in primary]
            table["se_untr"] = [m["se_" + q] for m in variants["f_untrunc"]]
            slope = np.gradient(table["primary"], zs)
            var = table["bar"] ** 2 + ref["y_read_err"].to_numpy() ** 2
            var += table["se"] ** 2 + (slope * DEPTH_SIGMA[beam]) ** 2
            table["pull"] = (table["primary"] - y) / np.sqrt(var)
            chi2 = (table["pull"] ** 2).sum()
            verdict = "PASS" if chi2 <= CHI2_95 else "FAIL"
            if (beam, q) == (150, "y_F"):
                verdict = "no verdict (protocol)"
                table["paper_inset"] = ref["y_inset"].to_numpy()
            print(f"\n  {q}: chi2 {chi2:.1f} / 6 points, limit 12.6: {verdict}")
            print(table.round(2).to_string(index=False))
            ratios = (f"{n} {np.mean(table[n] / y):.2f}" for n in variants)
            print("  mean sim / paper: " + ", ".join(ratios))


if __name__ == "__main__":
    main()
