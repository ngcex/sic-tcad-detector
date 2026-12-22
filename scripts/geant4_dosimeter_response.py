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

Not modelled: the rest of the detector (substrate, metal, package, air gaps), a small
detector's edges, beam spectrum and divergence, recombination and charge collection.
"""

import argparse
import csv
import math

import geant4_pybind as g4

from geant4_microdosimeter import (
    CUT_FRACTION,
    HADRONIC,
    STEP_FRACTION,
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


class DoseScorer(g4.G4VSensitiveDetector):
    """Energy deposited in the slab: sums over events of the event total and its square."""

    def __init__(self):
        super().__init__("Slab")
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
    """Water cube with the slab, inside a region ("Near") that has the fine cut."""

    def __init__(self, depth, thickness):
        super().__init__()
        self.depth, self.thickness = depth, thickness

    def Construct(self):
        nist = g4.G4NistManager.Instance()
        vacuum = nist.FindOrBuildMaterial("G4_Galactic")
        water = nist.FindOrBuildMaterial("G4_WATER")
        self.materials = {
            "sic": compound("SiC", SiC4H_Parameters().rho, Si=1, C=1),
            "water": water,
        }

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
        return world

    def ConstructSDandField(self):
        self.scorer = DoseScorer()
        g4.G4SDManager.GetSDMpointer().AddNewDetector(self.scorer)
        self.slab.SetSensitiveDetector(self.scorer)


def dose(run, phantom, material, events):
    """(dose per unit fluence, its standard error) in MeV cm2/g for a slab of ``material``."""
    phantom.slab.SetMaterial(phantom.materials[material])
    run.GeometryHasBeenModified()
    phantom.scorer.reset()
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
    phantom = Phantom(args.depth_mm * g4.mm, thickness)
    run, _physics, actions = initialize(
        phantom,
        None if args.hadronic == "none" else args.hadronic,
        lambda: beam_actions(args.particle, args.energy_MeV[0] * g4.MeV, 0, -1 * g4.mm),
        args.seed,
        [f"/run/setCut {COARSE_CUT / g4.um} um"],
    )
    # After initialize(): without the geometry the command does nothing, silently.
    g4.G4UImanager.GetUIpointer().ApplyCommand(
        f"/run/setCutForRegion Near {CUT_FRACTION * args.slab_um} um"
    )
    for energy in args.energy_MeV:
        actions.beam.gun.SetParticleEnergy(energy * g4.MeV)
        sic, se_sic = dose(run, phantom, "sic", args.events)
        water, se_water = dose(run, phantom, "water", args.events)
        if not water > 0:
            raise SystemExit(f"no dose to water at this depth for {energy:g} MeV")
        ratio = sic / water
        se_ratio = math.hypot(se_sic / water, ratio * se_water / water)
        reference = stopping_ratio(args.particle, energy, args.depth_mm)
        doses = (sic, se_sic, water, se_water, ratio, se_ratio)
        yield (energy, args.depth_mm, args.events, *doses, reference)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--particle", default="proton", help="Geant4 name: proton, e-...")
    p.add_argument("--energy-MeV", type=float, nargs="+", default=[62.0, 150.0])
    p.add_argument("--depth-mm", type=float, default=10.0, help="water before the slab")
    p.add_argument("--slab-um", type=float, default=10.0, help="slab thickness")
    p.add_argument(
        "--events", type=int, default=50_000, help="primaries per energy and material"
    )
    p.add_argument("--hadronic", choices=["none", *HADRONIC], default="QGSP_BIC")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--output", required=True, help="CSV file to write")
    args = p.parse_args()
    if not min(args.energy_MeV) > 0:
        p.error("--energy-MeV must be > 0")
    if not (args.slab_um > 0 and args.seed > 0 and args.events > 1):
        p.error("--slab-um and --seed must be > 0, --events > 1")
    margin, slab = MARGIN / g4.mm, args.slab_um / 1000
    if not margin < args.depth_mm < PHANTOM / g4.mm - margin - slab:
        p.error(f"the slab must be more than {margin:g} mm inside the 300 mm of water")
    return args


def main():
    args = parse_args()
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(COLUMNS)
        for row in simulate(args):
            writer.writerow("" if v is None else f"{v:.6g}" for v in row)
            f.flush()


if __name__ == "__main__":
    main()
