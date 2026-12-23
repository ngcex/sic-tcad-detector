"""Geant4 event file for the microdosimetry pipeline: a beam on one SiC sensitive volume.

    uv run --extra geant4 python scripts/geant4_microdosimeter.py --output events.csv

Writes the CSV read by ``etna.run_microdosimetry`` / the Microdosimetry page: one row per
energy-depositing step in the SV, ``event_id,x,y,z,edep`` in cm and keV, x and y from the
SV centre, z = depth from the entrance face (0 <= z <= thickness). Geometry, frame and
beam are those of ``etna.core.mc_transport.sample_track_events``: a parallel beam along +z,
uniform over the entrance face of the SV plus ``--surround-um`` of SiC on every side, in
vacuum. The surround supplies the delta rays that enter the SV; events that leave nothing
in the SV have no row.

``--water-mm`` puts that much water in front of the SV, against its entrance face (there is
then no SiC upstream), so it is the depth in water. The water is wide enough to keep the
scattered protons, the beam is not widened: use an SV of some mm, because scattering empties
a narrow beam. ``--energy-sigma-MeV`` is the Gaussian spread of the beam energy.

Physics: the constructors of Geant4's QGSP_BIC list, with G4EmStandardPhysics_option4 for
the electromagnetic part; ``--hadronic QGSP_BERT`` swaps the inelastic hadron model only
(Bertini for the Binary cascade). Not modelled: the real stack (p+, metal, oxide, package), beam
divergence, channeling in the crystal, charge collection (ETNA applies the CCE later).
"""

import argparse
import csv

import geant4_pybind as g4  # the first import offers to download the Geant4 datasets

from etna.core.sic_material import SiC4H_Parameters

# Production cut (e-, e+, gamma) as a fraction of the smallest SV side, the rule of
# etna.core.mc_transport.auto_tcut_keV: a delta ray too short to travel this far is
# deposited on the spot. A mm-scale default would make no delta rays at all here. For
# 0.5 um in SiC Geant4 sets the electron threshold to its 990 eV floor.
CUT_FRACTION = 0.05
# Longest step in the SV as a fraction of its thickness (depth resolution of the rows).
STEP_FRACTION = 0.1
# With water upstream the cut above is needed only near the SV. Elsewhere a delta ray
# shorter than COARSE_CUT is not made; none of these could cross MARGIN.
COARSE_CUT = 0.1 * g4.mm
MARGIN = 2 * COARSE_CUT


class Scorer(g4.G4VSensitiveDetector):
    """Writes one CSV row per energy-depositing step, at the step midpoint."""

    def __init__(self, writer):
        super().__init__("SV")
        self.writer = writer

    def Initialize(self, hits_collections):
        event = g4.G4EventManager.GetEventManager().GetConstCurrentEvent()
        self.event_id = event.GetEventID()

    def ProcessHits(self, step, history):
        edep = step.GetTotalEnergyDeposit()
        if edep > 0:
            pre = step.GetPreStepPoint().GetPosition()
            mid = (pre + step.GetPostStepPoint().GetPosition()) / 2 / g4.cm
            row = (f"{v:.6g}" for v in (mid.x, mid.y, mid.z, edep / g4.keV))
            self.writer.writerow([self.event_id, *row])
        return True


class Detector(g4.G4VUserDetectorConstruction):
    """SV [-w/2, w/2]^2 x [0, t], in a SiC surround if it is > 0, in vacuum. With ``water``
    > 0 a slab of water of that thickness replaces everything upstream of z = 0."""

    water = 0.0

    def __init__(self, width, thickness, surround, writer):
        super().__init__()
        self.width, self.thickness, self.surround = width, thickness, surround
        self.writer = writer

    def Construct(self):
        nist = g4.G4NistManager.Instance()
        vacuum = nist.FindOrBuildMaterial("G4_Galactic")
        sic = compound("SiC", SiC4H_Parameters().rho, Si=1, C=1)

        if self.water > 0:
            return self.behind_water(vacuum, sic)
        half_xy, half_z = self.width / 2, self.thickness / 2
        outer_xy, outer_z = half_xy + self.surround, half_z + self.surround
        world = place("World", vacuum, 2 * outer_xy, 2 * outer_z + half_z, None, 0)
        if self.surround > 0:
            block = place("Surround", sic, outer_xy, outer_z, world, half_z)
            sv = place("SV", sic, half_xy, half_z, block, 0)
        else:
            sv = place("SV", sic, half_xy, half_z, world, half_z)
        self.set_sv(sv)
        return world

    def behind_water(self, vacuum, sic):
        """Water [-water, 0], then the SiC with the SV flush with its front face. The SiC
        and the last MARGIN of water are the region "Near", which has the fine cut."""
        half_xy, back = self.width / 2, self.thickness + self.surround
        outer_xy = half_xy + self.surround
        near_water = min(MARGIN, self.water)
        wide = outer_xy + self.water / 4  # multiple scattering: sd ~ 2 % of the depth
        half_length = self.water + back
        water = g4.G4NistManager.Instance().FindOrBuildMaterial("G4_WATER")
        world = place("World", vacuum, 1.1 * wide, 1.1 * half_length, None, 0)
        slab = place("Water", water, wide, self.water / 2, world, -self.water / 2)
        near_z = (self.water - near_water) / 2
        near = place("NearWater", water, wide, near_water / 2, slab, near_z)
        block = place("Surround", sic, outer_xy, back / 2, world, back / 2)
        sv_z = (self.thickness - back) / 2
        self.set_sv(place("SV", sic, half_xy, self.thickness / 2, block, sv_z))
        self.region = g4.G4Region("Near")
        for volume in (near, block):
            self.region.AddRootLogicalVolume(volume.GetLogicalVolume())
        return world

    def set_sv(self, volume):
        self.sv = volume.GetLogicalVolume()
        self.limits = g4.G4UserLimits(STEP_FRACTION * self.thickness)
        self.sv.SetUserLimits(self.limits)

    def ConstructSDandField(self):
        self.scorer = Scorer(self.writer)
        g4.G4SDManager.GetSDMpointer().AddNewDetector(self.scorer)
        self.sv.SetSensitiveDetector(self.scorer)


def compound(name, density, **atoms):
    """Material of ``density`` (g/cm3) from its chemical formula, e.g. Si=1, C=1."""
    material = g4.G4Material(name, density * g4.g / g4.cm3, len(atoms))
    for symbol, n in atoms.items():
        element = g4.G4NistManager.Instance().FindOrBuildElement(symbol)
        material.AddElement(element, n)
    return material


def place(name, material, half_xy, half_z, mother, z):
    """Box centred at (0, 0, z) of the placed volume ``mother`` (None: the world)."""
    solid = g4.G4Box(name, half_xy, half_xy, half_z)
    logical = g4.G4LogicalVolume(solid, material, name)
    mother_logical = mother.GetLogicalVolume() if mother else None
    centre = g4.G4ThreeVector(0, 0, z)
    return g4.G4PVPlacement(None, centre, logical, name, mother_logical, False, 0)


HADRONIC = {
    "QGSP_BIC": g4.G4HadronPhysicsQGSP_BIC,
    "QGSP_BERT": g4.G4HadronPhysicsQGSP_BERT,
}


class Physics(g4.G4VModularPhysicsList):
    """The constructors of QGSP_BIC, with option4 instead of the standard EM physics and
    the inelastic hadron physics ``hadronic`` (a key of HADRONIC, or None: EM only)."""

    def __init__(self, hadronic):
        super().__init__()
        nuclear = hadronic and (
            g4.G4EmExtraPhysics,
            g4.G4DecayPhysics,
            g4.G4HadronElasticPhysics,
            HADRONIC[hadronic],
            g4.G4StoppingPhysics,
            g4.G4IonPhysics,
            g4.G4NeutronTrackingCut,
        )
        for constructor in (
            g4.G4EmStandardPhysics_option4,
            *(nuclear or ()),
            g4.G4StepLimiterPhysics,  # applies the G4UserLimits of the SV
        ):
            self.RegisterPhysics(constructor())


class Beam(g4.G4VUserPrimaryGeneratorAction):
    """Parallel beam along +z, uniform over a square of half-side ``half`` at ``z``, with a
    Gaussian energy spread ``sigma``."""

    sigma = 0.0

    def __init__(self, particle, energy, half, z):
        super().__init__()
        self.half, self.z, self.energy = half, z, energy
        self.gun = g4.G4ParticleGun(1)
        self.gun.SetParticleDefinition(particle)
        self.gun.SetParticleEnergy(energy)
        self.gun.SetParticleMomentumDirection(g4.G4ThreeVector(0, 0, 1))

    def GeneratePrimaries(self, event):
        x, y = ((2 * g4.G4UniformRand() - 1) * self.half for _ in range(2))
        self.gun.SetParticlePosition(g4.G4ThreeVector(x, y, self.z))
        if self.sigma > 0:
            energy = g4.G4RandGauss.shoot(self.energy, self.sigma)
            self.gun.SetParticleEnergy(max(energy, 0.0))
        self.gun.GeneratePrimaryVertex(event)


class Actions(g4.G4VUserActionInitialization):
    def __init__(self, beam_args):
        super().__init__()
        self.beam_args = beam_args

    def Build(self):
        self.beam = Beam(*self.beam_args)
        self.SetUserAction(self.beam)


def beam_actions(particle, energy, beam_half, beam_z):
    """``Actions`` of a parallel beam; call it once the particles exist."""
    definition = g4.G4ParticleTable.GetParticleTable().FindParticle(particle)
    if definition is None:
        raise SystemExit(f"Geant4 has no particle named {particle!r}")
    return Actions((definition, energy, beam_half, beam_z))


def initialize(detector, hadronic, make_actions, seed, commands=()):
    """Initialized run manager (one per process), with the user objects the caller must
    keep alive until ``BeamOn`` is over. ``make_actions`` is called once the particles
    exist; ``commands`` are UI commands applied before the initialisation, because
    SetDefaultCutValue() in Python is reset by Initialize()."""
    g4.G4Random.setTheSeed(seed)
    run = g4.G4RunManagerFactory.CreateRunManager(g4.G4RunManagerType.SerialOnly)
    run.SetUserInitialization(detector)
    physics = Physics(hadronic)
    run.SetUserInitialization(physics)
    physics.ConstructParticle()
    actions = make_actions()
    run.SetUserInitialization(actions)
    for command in ("/process/em/verbose 0", "/process/had/verbose 0", *commands):
        g4.G4UImanager.GetUIpointer().ApplyCommand(command)
    run.Initialize()
    return run, physics, actions


def simulate(args, writer):
    width, thickness = args.sv_width_um * g4.um, args.sv_thickness_um * g4.um
    surround = args.surround_um * g4.um
    # getattr: other scripts build ``args`` by hand, without the two options.
    water = getattr(args, "water_mm", 0.0) * g4.mm
    detector = Detector(width, thickness, surround, writer)
    detector.water = water

    def make_actions():
        energy = args.energy_MeV * g4.MeV
        start = -water if water > 0 else -surround
        return beam_actions(args.particle, energy, width / 2 + surround, start)

    fine = f"{CUT_FRACTION * min(width, thickness) / g4.um} um"
    cut = f"/run/setCut {COARSE_CUT / g4.um} um" if water > 0 else f"/run/setCut {fine}"
    run, _physics, actions = initialize(
        detector, args.hadronic, make_actions, args.seed, [cut]
    )
    if water > 0:  # after initialize(): without the geometry it does nothing, silently
        g4.G4UImanager.GetUIpointer().ApplyCommand(f"/run/setCutForRegion Near {fine}")
    actions.beam.sigma = getattr(args, "energy_sigma_MeV", 0.0) * g4.MeV
    run.BeamOn(args.events)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--particle", default="proton", help="Geant4 name: proton, alpha...")
    p.add_argument(
        "--energy-MeV", type=float, default=62.0, help="total kinetic energy"
    )
    p.add_argument("--energy-sigma-MeV", type=float, default=0.0, help="beam spread")
    p.add_argument("--events", type=int, default=100_000, help="number of primaries")
    p.add_argument("--sv-width-um", type=float, default=100.0, help="square footprint")
    p.add_argument("--sv-thickness-um", type=float, default=10.0)
    p.add_argument(
        "--surround-um",
        type=float,
        default=100.0,
        help="SiC on every side of the SV, the beam side included (it slows the beam: "
        "use 0, a bare SV, for short-range particles)",
    )
    p.add_argument(
        "--water-mm",
        type=float,
        default=0.0,
        help="water in front of the SV, against its face (default: none)",
    )
    p.add_argument(
        "--hadronic",
        choices=HADRONIC,
        default="QGSP_BIC",
        help="inelastic hadron physics (default: %(default)s)",
    )
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--output", required=True, help="CSV file to write")
    args = p.parse_args()
    for name in ("energy_MeV", "events", "sv_width_um", "sv_thickness_um", "seed"):
        if not getattr(args, name) > 0:
            p.error(f"--{name.replace('_', '-')} must be > 0")
    for name in ("surround_um", "water_mm", "energy_sigma_MeV"):
        if not getattr(args, name) >= 0:
            p.error(f"--{name.replace('_', '-')} must be >= 0")
    return args


def main():
    args = parse_args()
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["event_id", "x", "y", "z", "edep"])
        simulate(args, writer)


if __name__ == "__main__":
    main()
