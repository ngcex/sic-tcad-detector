"""Geant4 dose to a thin SiC slab against dose to water at the same depth in water.

    uv run --extra geant4 python scripts/geant4_dosimeter_response.py --output ratio.csv

Geometry: a water cube of 30 cm in vacuum, a pencil beam along +z on the centre of the face
z = 0, and a slab of ``--slab-um`` at z = ``--depth-mm`` (its entrance face), as wide as the
cube. Each energy is run twice: the slab in SiC, then the same slab in water. The wide slab
under a pencil beam scores what a small detector scores on the axis of a broad uniform beam
(reciprocity), so the doses are per unit primary fluence, in MeV cm2/g, and compare
directly with mass stopping powers. ``ratio`` = dose to SiC / dose to water.

``stopping_ratio`` is ETNA's (S/rho)_SiC / (S/rho)_water (electronic, NIST + Bragg) at the
CSDA energy of the beam at the slab; protons and alphas only. ``--hadronic none`` leaves
the electromagnetic physics alone; otherwise the list is that of geant4_microdosimeter.py.

Optional, all absent by default: an epoxy window in front of the slab (``--window-mm``), the
SiC substrate (``--substrate-um``) and an aluminium layer (``--holder-mm``) behind it, each
as wide as the cube and in place of water, in the SiC run only: dose_water stays the dose to
undisturbed water. They add columns ``<layer>_per_slab``: energy in the layer / energy in
the slab. For the substrate that bounds what it could add to the signal (every pair
collected); epoxy and aluminium make no SiC pairs, so theirs is only an energy.
``--spectrum`` draws the energy of each primary from a CSV file of ``energy_MeV,weight``
rows (discrete lines, weight = number of particles); ``energy_MeV`` is then the mean.

Not modelled: metal, circuit board, air gaps, a small detector's edges (so the side wall of
the holder and oblique incidence), beam divergence and the electrons that contaminate a
clinical photon beam, recombination and charge collection.
"""

import argparse
import csv
import math

import geant4_pybind as g4

from geant4_microdosimeter import (
    CUT_FRACTION,
    HADRONIC,
    STEP_FRACTION,
    Actions,
    Beam,
    beam_actions,
    compound,
    initialize,
    place,
)

from etna.core.sic_material import SiC4H_Parameters
from etna.core.stopping_power import PROGRAMS, mass_stopping, residual_energy_MeV

PHANTOM = 30 * g4.cm
# The cut of the slab (CUT_FRACTION of its thickness) is needed only near it. Elsewhere a
# delta ray shorter than COARSE_CUT is not made; none of these could cross MARGIN.
COARSE_CUT = 0.1 * g4.mm
MARGIN = 2 * COARSE_CUT
COLUMNS = (
    "energy_MeV depth_mm events dose_sic se_sic dose_water se_water ratio se_ratio "
    "stopping_ratio"
).split()
LAYERS = ("window", "substrate", "holder")


class DoseScorer(g4.G4VSensitiveDetector):
    """Energy deposited in a volume: sums over events of the event total and its square."""

    def __init__(self, name="Slab"):
        super().__init__(name)
        self.reset()

    def reset(self):
        self.total = self.squares = self.event = 0.0

    def ProcessHits(self, step, history):
        self.event += step.GetTotalEnergyDeposit()
        return True

    def EndOfEvent(self, hits_collections):
        self.total += self.event
        self.squares += self.event**2
        self.event = 0.0


class Phantom(g4.G4VUserDetectorConstruction):
    """Water cube with the slab, inside a region ("Near") that has the fine cut.

    ``layers``: {name of LAYERS: thickness}, those that are not 0."""

    def __init__(self, depth, thickness, layers, epoxy_density):
        super().__init__()
        self.depth, self.thickness = depth, thickness
        self.layers, self.epoxy_density = layers, epoxy_density

    def Construct(self):
        nist = g4.G4NistManager.Instance()
        vacuum = nist.FindOrBuildMaterial("G4_Galactic")
        water = nist.FindOrBuildMaterial("G4_WATER")
        self.materials = {
            "sic": compound("SiC", SiC4H_Parameters().rho, Si=1, C=1),
            "water": water,
        }
        if "window" in self.layers:  # cured bisphenol-A epoxy, without filler
            epoxy = compound("Epoxy", self.epoxy_density, C=21, H=24, O=4)
            self.materials["window"] = epoxy
        self.materials["substrate"] = self.materials["sic"]
        if "holder" in self.layers:
            self.materials["holder"] = nist.FindOrBuildMaterial("G4_Al")

        half, half_slab = PHANTOM / 2, self.thickness / 2
        centre = self.depth + half_slab
        world = place("World", vacuum, PHANTOM, PHANTOM, None, 0)
        cube = place("Phantom", water, half, half, world, half)
        near = place("Near", water, half, half_slab + MARGIN, cube, centre - half)
        self.slab = place("Slab", water, half, half_slab, near, 0).GetLogicalVolume()
        self.limits = g4.G4UserLimits(STEP_FRACTION * self.thickness)
        self.slab.SetUserLimits(self.limits)
        self.region = g4.G4Region("Near")
        self.region.AddRootLogicalVolume(near.GetLogicalVolume())

        # Each layer is cut where it leaves Near: only its first MARGIN has the fine cut.
        self.pieces = {name: [] for name in self.layers}
        near_from, near_to = centre - half_slab - MARGIN, centre + half_slab + MARGIN
        back = self.depth + self.thickness
        for name, size in self.layers.items():
            start = self.depth - size if name == "window" else back
            stop = start + size
            back = max(back, stop)
            for a, b, mother, origin in (
                (start, min(stop, near_from), cube, half),
                (max(start, near_from), min(stop, near_to), near, centre),
                (max(start, near_to), stop, cube, half),
            ):
                if b > a:
                    z = (a + b) / 2 - origin
                    piece = place(name, water, half, (b - a) / 2, mother, z)
                    self.pieces[name].append(piece.GetLogicalVolume())
        return world

    def ConstructSDandField(self):
        self.scorer = DoseScorer()
        g4.G4SDManager.GetSDMpointer().AddNewDetector(self.scorer)
        self.slab.SetSensitiveDetector(self.scorer)
        self.layer_scorers = {name: DoseScorer(name) for name in self.layers}
        for name, scorer in self.layer_scorers.items():
            g4.G4SDManager.GetSDMpointer().AddNewDetector(scorer)
            for piece in self.pieces[name]:
                piece.SetSensitiveDetector(scorer)


class SpectrumBeam(Beam):
    """``Beam`` whose primaries take their energy from ``lines``, [(energy, weight)]."""

    lines = ()

    def GeneratePrimaries(self, event):
        left = g4.G4UniformRand() * sum(weight for _, weight in self.lines)
        for energy, weight in self.lines:
            left -= weight
            if left < 0:
                break
        self.gun.SetParticleEnergy(energy)
        super().GeneratePrimaries(event)


class SpectrumActions(Actions):
    def Build(self):
        self.beam = SpectrumBeam(*self.beam_args)
        self.SetUserAction(self.beam)


def read_spectrum(path):
    """[(energy in MeV, weight)] of a CSV file with the columns energy_MeV and weight."""
    with open(path, newline="") as f:
        lines = [
            (float(r["energy_MeV"]), float(r["weight"])) for r in csv.DictReader(f)
        ]
    if not lines or min(lines)[0] <= 0 or min(w for _, w in lines) < 0:
        raise ValueError("needs energies > 0 and weights >= 0")
    lines = [line for line in lines if line[1] > 0]
    if not lines:
        raise ValueError("all its weights are 0")
    return lines


def dose(run, phantom, material, events):
    """(dose per unit fluence, its standard error) in MeV cm2/g for a slab of ``material``;
    the layers are of water when the slab is."""
    phantom.slab.SetMaterial(phantom.materials[material])
    for name, pieces in phantom.pieces.items():
        for piece in pieces:
            layer = "water" if material == "water" else name
            piece.SetMaterial(phantom.materials[layer])
    run.GeometryHasBeenModified()
    for scorer in (phantom.scorer, *phantom.layer_scorers.values()):
        scorer.reset()
    run.BeamOn(events)
    mean = phantom.scorer.total / events
    variance = (phantom.scorer.squares / events - mean**2) / (events - 1)
    mass_thickness = phantom.materials[material].GetDensity() * phantom.thickness
    unit = mass_thickness * g4.MeV * g4.cm2 / g4.g
    return mean / unit, math.sqrt(variance) / unit


def stopping_ratio(particle, energy_MeV, depth_mm):
    """ETNA's SiC/water mass stopping-power ratio at the slab; None if it has none."""
    if particle not in PROGRAMS:
        return None
    local = residual_energy_MeV(particle, "water", energy_MeV, depth_mm / 10)
    if not local > 0:
        return None
    return float(
        mass_stopping(particle, "sic", local) / mass_stopping(particle, "water", local)
    )


def simulate(args):
    thickness = args.slab_um * g4.um
    layers = {k: v * g4.mm for k, v in layers_mm(args).items()}
    phantom = Phantom(args.depth_mm * g4.mm, thickness, layers, args.epoxy_density)

    def make_actions():
        first = args.energy_MeV[0] * g4.MeV
        actions = beam_actions(args.particle, first, 0, -1 * g4.mm)
        return SpectrumActions(actions.beam_args) if args.lines else actions

    run, _physics, actions = initialize(
        phantom,
        None if args.hadronic == "none" else args.hadronic,
        make_actions,
        args.seed,
        [f"/run/setCut {COARSE_CUT / g4.um} um"],
    )
    # After initialize(): without the geometry the command does nothing, silently.
    g4.G4UImanager.GetUIpointer().ApplyCommand(
        f"/run/setCutForRegion Near {CUT_FRACTION * args.slab_um} um"
    )
    if args.lines:
        actions.beam.lines = [(energy * g4.MeV, w) for energy, w in args.lines]
    for energy in args.energy_MeV:
        actions.beam.gun.SetParticleEnergy(energy * g4.MeV)
        sic, se_sic = dose(run, phantom, "sic", args.events)
        slab_energy = phantom.scorer.total
        layer_energies = [s.total for s in phantom.layer_scorers.values()]
        water, se_water = dose(run, phantom, "water", args.events)
        if not min(sic, water) > 0:
            raise SystemExit(f"no dose at this depth for {energy:g} MeV")
        extra = [energy_in / slab_energy for energy_in in layer_energies]
        ratio = sic / water
        se_ratio = math.hypot(se_sic / water, ratio * se_water / water)
        reference = None
        if not args.lines:
            reference = stopping_ratio(args.particle, energy, args.depth_mm)
        doses = (sic, se_sic, water, se_water, ratio, se_ratio)
        yield (energy, args.depth_mm, args.events, *doses, reference, *extra)


def layers_mm(args):
    """{layer: thickness in mm} of the layers that are present, in the order of LAYERS."""
    sizes = (args.window_mm, args.substrate_um / 1000, args.holder_mm)
    return {name: size for name, size in zip(LAYERS, sizes) if size != 0}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--particle", default="proton", help="Geant4 name: proton, e-...")
    energy = p.add_mutually_exclusive_group()
    energy.add_argument("--energy-MeV", type=float, nargs="+", default=[62.0, 150.0])
    energy.add_argument("--spectrum", help="CSV file: energy_MeV,weight")
    p.add_argument("--depth-mm", type=float, default=10.0, help="water before the slab")
    p.add_argument("--slab-um", type=float, default=10.0, help="slab thickness")
    p.add_argument("--window-mm", type=float, default=0.0, help="epoxy before the slab")
    p.add_argument("--epoxy-density", type=float, default=1.2, help="g/cm3 (assumed)")
    p.add_argument("--substrate-um", type=float, default=0.0, help="SiC after the slab")
    p.add_argument(
        "--holder-mm", type=float, default=0.0, help="Al after the substrate"
    )
    p.add_argument(
        "--events", type=int, default=50_000, help="primaries per energy and material"
    )
    p.add_argument("--hadronic", choices=["none", *HADRONIC], default="QGSP_BIC")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--output", required=True, help="CSV file to write")
    args = p.parse_args()
    args.lines = None
    if args.spectrum:
        try:
            args.lines = read_spectrum(args.spectrum)
        except (OSError, KeyError, TypeError, ValueError) as error:
            p.error(f"--spectrum {args.spectrum}: {error!r}")
        total = sum(w for _, w in args.lines)
        args.energy_MeV = [sum(e * w for e, w in args.lines) / total]
    if not min(args.energy_MeV) > 0:
        p.error("--energy-MeV must be > 0")
    if not (args.slab_um > 0 and args.seed > 0 and args.events > 1):
        p.error("--slab-um and --seed must be > 0, --events > 1")
    margin, slab = MARGIN / g4.mm, args.slab_um / 1000
    if not margin < args.depth_mm < PHANTOM / g4.mm - margin - slab:
        p.error(f"the slab must be more than {margin:g} mm inside the 300 mm of water")
    sizes = layers_mm(args)
    if not (min(sizes.values(), default=0) >= 0 and args.epoxy_density > 0):
        p.error("the layers must be >= 0, --epoxy-density > 0")
    if not args.window_mm < args.depth_mm:
        p.error("--window-mm must be less than --depth-mm")
    behind = args.substrate_um / 1000 + args.holder_mm
    if not args.depth_mm + slab + behind < PHANTOM / g4.mm:
        p.error("the layers must end inside the 300 mm of water")
    return args


def main():
    args = parse_args()
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([*COLUMNS, *(f"{name}_per_slab" for name in layers_mm(args))])
        for row in simulate(args):
            writer.writerow("" if v is None else f"{v:.6g}" for v in row)
            f.flush()


if __name__ == "__main__":
    main()
