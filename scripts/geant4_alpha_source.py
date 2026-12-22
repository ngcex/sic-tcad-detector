"""Geant4 alpha source in front of a SiC detector: the energy that arrives at the epi.

    uv run --extra geant4 python scripts/geant4_alpha_source.py --output-prefix am241

Layers along +z, all normal to it: source | --foil | gap | --metal | --passivation | p+ |
epi. Only the layers given on the command line exist; the default is 241Am through 8 mm of
air on bare SiC. Writes two CSV files, by nuclide:

- PREFIX_spectrum.csv: ``energy_MeV`` (bin centre), ``counts``: kinetic energy of the
  alphas when they enter the epi.
- PREFIX_depth_dose.csv: ``z_um`` (bin centre, from the SiC surface: the p+ comes first),
  ``dEdz_keV_per_um``: mean energy deposited per emitted alpha.

It prints the mean and the most probable arriving energy (maximum of the spectrum smoothed
with a Gaussian of MODE_SIGMA_KEV) and the energy balance of the whole geometry.

By default the alphas leave one point along +z. ``--source-diameter-mm`` gives a uniform
disc that emits isotropically; only directions towards the detector face are drawn.
Physics: as geant4_microdosimeter.py, with Geant4's default production cut (delta rays
here have at most 3 keV). Not modelled: self-absorption in the source, collimator, tilt,
channeling, charge collection.
"""

import argparse
import csv
from collections import Counter

import geant4_pybind as g4
import numpy as np
from geant4_microdosimeter import compound, initialize, place

from etna.core.sic_material import SiC4H_Parameters

# Alpha lines above 1 % (keV, %): LNHB / DDEP, www.lnhb.fr/nuclides, read 2026-12-22.
LINES = {
    "239Pu": [(5156.59, 70.79), (5143.82, 17.14), (5105.81, 11.87)],
    "241Am": [(5485.56, 84.45), (5442.86, 13.23), (5388.25, 1.66)],
    "244Cm": [(5804.77, 76.7), (5762.65, 23.3)],
}
SOURCES = {"241Am": ["241Am"], "mixed": ["239Pu", "241Am", "244Cm"]}
SI3N4_DENSITY = 3.17  # g/cm3, bulk (assumed); deposited films can be lighter
SPECTRUM_BIN_KEV = 10
MODE_SIGMA_KEV = 20
MARGIN = 50 * g4.mm  # of every layer around the source and the detector


class Stack(g4.G4VUserDetectorConstruction):
    """Slabs [(material, thickness)] in vacuum; z = 0 is the SiC surface, the last two
    slabs are the p+ and the epi."""

    def __init__(self, slabs, half_xy, max_step):
        super().__init__()
        self.slabs, self.half_xy = slabs, half_xy
        self.limits = g4.G4UserLimits(max_step)

    def Construct(self):
        nist = g4.G4NistManager.Instance()
        compound("SiC", SiC4H_Parameters().rho, Si=1, C=1)
        compound("Si3N4", SI3N4_DENSITY, Si=3, N=4)
        vacuum = nist.FindOrBuildMaterial("G4_Galactic")
        half_z = 1.1 * sum(t for _, t in self.slabs)
        world = place("World", vacuum, 1.1 * self.half_xy, half_z, None, 0)
        z = -sum(t for _, t in self.slabs[:-2])
        for name, thickness in self.slabs:
            if thickness > 0:
                material = nist.FindOrBuildMaterial(name)
                if material is None:
                    raise SystemExit(f"Geant4 has no material named {name!r}")
                centre = z + thickness / 2
                slab = place(name, material, self.half_xy, thickness / 2, world, centre)
                if name == "SiC":
                    slab.GetLogicalVolume().SetUserLimits(self.limits)
            z += thickness
        return world


class Source(g4.G4VUserPrimaryGeneratorAction):
    """Alphas from a disc ``distance`` before the epi face ``z_epi``; the nuclides take
    turns (equal activities)."""

    def __init__(self, nuclides, diameter, detector_width, distance, z_epi):
        super().__init__()
        self.nuclides, self.radius = nuclides, diameter / 2
        self.half, self.distance, self.z_epi = detector_width / 2, distance, z_epi
        self.gun = g4.G4ParticleGun(1)
        self.gun.SetParticleDefinition(g4.G4Alpha.Definition())
        self.emitted = Counter()
        self.energy = 0.0

    def ray(self):
        """Start (x, y) and direction. Isotropic emission crosses a plane at the distance d
        with density ~ d / r^3: uniform points on it are kept with probability (d / r)^3."""
        if self.radius == 0:
            return 0, 0, g4.G4ThreeVector(0, 0, 1)
        while True:
            x, y = (self.uniform(self.radius) for _ in range(2))
            if x * x + y * y > self.radius**2:
                continue
            to = g4.G4ThreeVector(
                self.uniform(self.half) - x, self.uniform(self.half) - y, self.distance
            )
            if g4.G4UniformRand() < (self.distance / to.mag()) ** 3:
                return x, y, to.unit()

    @staticmethod
    def uniform(half):
        return (2 * g4.G4UniformRand() - 1) * half

    def GeneratePrimaries(self, event):
        self.nuclide = self.nuclides[event.GetEventID() % len(self.nuclides)]
        lines = LINES[self.nuclide]
        pick = g4.G4UniformRand() * sum(weight for _, weight in lines)
        for energy, weight in lines:
            pick -= weight
            if pick < 0:
                break
        x, y, direction = self.ray()
        self.gun.SetParticleEnergy(energy * g4.keV)
        self.gun.SetParticlePosition(g4.G4ThreeVector(x, y, self.z_epi - self.distance))
        self.gun.SetParticleMomentumDirection(direction)
        self.gun.GeneratePrimaryVertex(event)
        self.emitted[self.nuclide] += 1
        self.energy += energy


class Tally(g4.G4UserSteppingAction):
    """Arriving energies (keV) and depth-dose (keV per bin) by nuclide; energy deposited
    anywhere and energy that leaves the world, for the balance."""

    def __init__(self, source, depth_edges):
        super().__init__()
        self.source, self.width, self.n = source, depth_edges[1], len(depth_edges) - 1
        self.arrived = {nuclide: {} for nuclide in source.nuclides}  # by event
        self.dose = {nuclide: np.zeros(self.n) for nuclide in source.nuclides}
        self.deposited = self.escaped = 0.0

    def UserSteppingAction(self, step):
        pre, post = step.GetPreStepPoint(), step.GetPostStepPoint()
        nuclide = self.source.nuclide
        edep = step.GetTotalEnergyDeposit() / g4.keV
        if edep > 0:
            self.deposited += edep
            z = (pre.GetPosition().z + post.GetPosition().z) / 2 / g4.um
            if z >= 0:
                self.dose[nuclide][min(int(z / self.width), self.n - 1)] += edep
        status = post.GetStepStatus()
        if status == g4.G4StepStatus.fWorldBoundary:
            self.escaped += post.GetKineticEnergy() / g4.keV
        elif (
            status == g4.G4StepStatus.fGeomBoundary
            and step.GetTrack().GetTrackID() == 1
            and abs(post.GetPosition().z - self.source.z_epi) < 1e-6 * g4.mm
        ):
            event = g4.G4EventManager.GetEventManager().GetConstCurrentEvent()
            energy = post.GetKineticEnergy() / g4.keV
            self.arrived[nuclide].setdefault(event.GetEventID(), energy)


class Actions(g4.G4VUserActionInitialization):
    def __init__(self, source, tally):
        super().__init__()
        self.source, self.tally = source, tally

    def Build(self):
        self.SetUserAction(self.source)
        self.SetUserAction(self.tally)


def most_probable(energies):
    """Maximum of the 1 keV histogram smoothed with a Gaussian of MODE_SIGMA_KEV."""
    reach = 4 * MODE_SIGMA_KEV
    edges = np.arange(np.floor(min(energies)) - reach, max(energies) + reach + 2)
    kernel = np.exp(-0.5 * (np.arange(-reach, reach + 1) / MODE_SIGMA_KEV) ** 2)
    smooth = np.convolve(np.histogram(energies, edges)[0], kernel, mode="same")
    return edges[np.argmax(smooth)] + 0.5


def simulate(args):
    """The Source and the Tally after the run, and the depth bin edges (um)."""
    front = [*args.foil, (args.gap_material, args.gap_mm * 1e3)]
    front += [*args.metal, *args.passivation]
    slabs = [*front, ("SiC", args.p_plus_um), ("SiC", args.epi_um)]
    slabs = [(name, um * g4.um) for name, um in slabs]
    diameter, width = args.source_diameter_mm * g4.mm, args.detector_width_mm * g4.mm
    bins = int(np.ceil((args.p_plus_um + args.epi_um) / args.depth_bin_um - 1e-9))
    edges = np.arange(bins + 1) * args.depth_bin_um
    made = []

    def make_actions():
        distance = sum(thickness for _, thickness in slabs[:-1])
        z_epi = args.p_plus_um * g4.um
        source = Source(SOURCES[args.source], diameter, width, distance, z_epi)
        made.extend([source, Tally(source, edges)])
        return Actions(*made)

    half_xy = (diameter + width) / 2 + MARGIN
    stack = Stack(slabs, half_xy, args.depth_bin_um * g4.um)
    run, *_users = initialize(stack, "QGSP_BIC", make_actions, args.seed)
    run.BeamOn(args.events)
    return *made, edges


def write_rows(path, header, rows):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def report(args, source, tally, depth_edges):
    spectrum, depth = [], []
    for nuclide, emitted in source.emitted.items():
        energies = np.array(list(tally.arrived[nuclide].values()))
        text = f"{nuclide}: {energies.size} of {emitted} alphas reach the epi"
        if energies.size:
            text += (
                f", mean {energies.mean() / 1e3:.4f} MeV, most probable"
                f" {most_probable(energies) / 1e3:.4f} MeV, sd {energies.std():.1f} keV"
            )
        print(text)
        top = max(energy for energy, _ in LINES[nuclide])
        edges = np.arange(0, top + SPECTRUM_BIN_KEV, SPECTRUM_BIN_KEV)
        for low, n in zip(edges, np.histogram(energies, edges)[0], strict=False):
            spectrum.append([nuclide, f"{(low + SPECTRUM_BIN_KEV / 2) / 1e3:.6g}", n])
        for low, keV in zip(depth_edges, tally.dose[nuclide], strict=False):
            z = low + args.depth_bin_um / 2
            depth.append(
                [nuclide, f"{z:.6g}", f"{keV / emitted / args.depth_bin_um:.6g}"]
            )
    out = tally.deposited + tally.escaped
    print(
        f"energy balance: out/in = {out / source.energy:.6f}"
        f" ({tally.escaped / source.energy:.2e} leaves the geometry)"
    )
    prefix = args.output_prefix
    write_rows(f"{prefix}_spectrum.csv", ["nuclide", "energy_MeV", "counts"], spectrum)
    header = ["nuclide", "z_um", "dEdz_keV_per_um"]
    write_rows(f"{prefix}_depth_dose.csv", header, depth)


def layer(text):
    """'G4_Au:1.4' -> ('G4_Au', 1.4)"""
    material, um = text.split(":")
    if not float(um) >= 0:
        raise ValueError(text)
    return material, float(um)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--source", choices=SOURCES, default="241Am")
    p.add_argument("--events", type=int, default=10_000, help="alphas, all nuclides")
    for name, text in (
        ("foil", "cover of the source"),
        ("metal", "front metal of the detector"),
        ("passivation", "between the metal and the SiC (the order hardly matters)"),
    ):
        p.add_argument(
            f"--{name}",
            type=layer,
            nargs="+",
            default=[],
            metavar="MATERIAL:UM",
            help=f"{text}: Geant4 material (or Si3N4) and thickness in um, in beam order",
        )
    p.add_argument("--gap-mm", type=float, default=8.0, help="source to detector")
    p.add_argument(
        "--gap-material", default="G4_AIR", help="G4_Galactic for a vacuum chamber"
    )
    p.add_argument("--p-plus-um", type=float, default=0.0, help="SiC before the epi")
    p.add_argument("--epi-um", type=float, default=50.0)
    p.add_argument(
        "--source-diameter-mm",
        type=float,
        default=0.0,
        help="isotropic disc; 0 (default): every alpha at normal incidence",
    )
    p.add_argument(
        "--detector-width-mm",
        type=float,
        default=3.0,
        help="square face the disc source is aimed at",
    )
    p.add_argument("--depth-bin-um", type=float, default=0.2)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument(
        "--output-prefix", required=True, help="path prefix of the CSV files"
    )
    args = p.parse_args()
    for name in ("events", "epi_um", "detector_width_mm", "depth_bin_um", "seed"):
        if not getattr(args, name) > 0:
            p.error(f"--{name.replace('_', '-')} must be > 0")
    for name in ("gap_mm", "p_plus_um", "source_diameter_mm"):
        if not getattr(args, name) >= 0:
            p.error(f"--{name.replace('_', '-')} must be >= 0")
    if args.source_diameter_mm > 0 and args.gap_mm == 0:
        p.error("--source-diameter-mm needs a gap")
    return args


def main():
    args = parse_args()
    report(args, *simulate(args))


if __name__ == "__main__":
    main()
