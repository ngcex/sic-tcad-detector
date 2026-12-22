"""Two Geant4 checks of the alpha / proton energy loss used by the benchmarks.

uv run --extra geant4 python lab/radiation_traps/bench/geant4_stopping.py   (~10 s)

1. Alphas of 239Pu, 241Am, 244Cm through 8 mm of dry air (G4_AIR), the geometry of
   Gsponer et al. (arXiv:2310.02047, section 2.3): energy left at the diode, against the
   NIST ASTAR CSDA ranges for dry air (matno 104, opened 2026-12-22). G4_AIR has the
   same stopping power as ASTAR (not an independent check), so air built from its
   elements is computed too.
2. Mass stopping power and CSDA range of alphas and protons in SiC: Geant4 against the
   NIST Si + C Bragg sum of ``etna.core.stopping_power``. Geant4 has no
   G4_SILICON_CARBIDE material, so SiC is built from its elements. The last two columns
   compare Geant4's SiC with the Bragg sum of Geant4's own Si and C, once as the NIST
   materials G4_Si / G4_C (which carry the PSTAR / ASTAR tables) and once as materials
   built from the elements (which use the per-element parametrisation, as SiC does).

Normal incidence; no source window, metal or passivation. Physics: G4EmStandardPhysics_
option4. Results: lab/radiation_traps/notes/LOG.md section 8, docs/VV_REPORT.md section 6.
"""

import geant4_pybind as g4  # the first import offers to download the Geant4 datasets
import numpy as np

from etna.core import stopping_power as sp

AIR_MM, EVENTS = 8.0, 2000
ISOTOPES = {"239Pu": 5.157, "241Am": 5.486, "244Cm": 5.805}  # main line, MeV
# ASTAR, dry air, 1.20479e-3 g/cm3: energy (MeV), CSDA range (g/cm2)
ASTAR_AIR_RHO = 1.20479e-3
ASTAR_AIR_S = {4.5: 818.6, 5.0: 761.2, 5.486: 713.5}  # total, MeV cm2/g
AIR_WEIGHTS = {"C": 0.000124, "N": 0.755267, "O": 0.231781, "Ar": 0.012827}  # ASTAR
ASTAR_AIR = np.array([
    [4.3, 3.494e-3], [4.4, 3.613e-3], [4.5, 3.734e-3], [4.6, 3.857e-3], [4.7, 3.982e-3],
    [4.8, 4.109e-3], [4.9, 4.238e-3], [5.0, 4.368e-3], [5.1, 4.500e-3], [5.157, 4.577e-3],
    [5.2, 4.634e-3], [5.486, 5.028e-3], [5.805, 5.484e-3]])  # fmt: skip
ENERGIES = {"alpha": [0.5, 1.0, 2.0, 3.0, 4.0, 4.765, 5.486, 8.0, 10.0, 20.0],
            "proton": [0.1, 0.5, 1.0, 1.9, 2.1, 5.0, 10.0, 30.0, 62.0, 62.4, 150.0]}  # fmt: skip


class Geometry(g4.G4VUserDetectorConstruction):
    """8 mm air slab in vacuum; SiC, Si and C blocks off the beam (dE/dx only)."""

    def Construct(self):
        nist = g4.G4NistManager.Instance()
        assert nist.FindOrBuildMaterial("G4_SILICON_CARBIDE") is None
        sic = g4.G4Material("SiC", sp.density("sic") * g4.g / g4.cm3, 2)
        sic.AddElement(nist.FindOrBuildElement("Si"), 1)
        sic.AddElement(nist.FindOrBuildElement("C"), 1)
        si_el = g4.G4Material("Si_element", 2.33 * g4.g / g4.cm3, 1)
        si_el.AddElement(nist.FindOrBuildElement("Si"), 1)
        c_el = g4.G4Material("C_element", 2.0 * g4.g / g4.cm3, 1)
        c_el.AddElement(nist.FindOrBuildElement("C"), 1)
        air_el = g4.G4Material("Air_element", ASTAR_AIR_RHO * g4.g / g4.cm3, 4)
        for symbol, fraction in AIR_WEIGHTS.items():
            air_el.AddElement(nist.FindOrBuildElement(symbol), fraction)
        vacuum, air, si, c = (
            nist.FindOrBuildMaterial(n)
            for n in ("G4_Galactic", "G4_AIR", "G4_Si", "G4_C")
        )
        self.materials = {"air": air, "air_el": air_el, "sic": sic, "si": si, "c": c,
                          "si_el": si_el, "c_el": c_el}  # fmt: skip
        world = self.place("World", vacuum, 50, None, 0, 0)
        half = AIR_MM / 2
        self.place("Air", air, half, world, 0, half, half_xy=20)
        for k, m in enumerate((sic, si, c, si_el, c_el, air_el)):
            self.place(m.GetName() + "_block", m, 1, world, -30, -30 + 10 * k)
        return world

    @staticmethod
    def place(name, material, half_z, mother, x, z, half_xy=None):
        half_xy = half_xy or half_z
        solid = g4.G4Box(name, half_xy * g4.mm, half_xy * g4.mm, half_z * g4.mm)
        logical = g4.G4LogicalVolume(solid, material, name)
        centre = g4.G4ThreeVector(x * g4.mm, 0, z * g4.mm)
        mother = mother.GetLogicalVolume() if mother else None
        return g4.G4PVPlacement(None, centre, logical, name, mother, False, 0)


class Gun(g4.G4VUserPrimaryGeneratorAction):
    def __init__(self):
        super().__init__()
        self.gun = g4.G4ParticleGun(1)
        self.gun.SetParticleDefinition(g4.G4Alpha.Definition())
        self.gun.SetParticleMomentumDirection(g4.G4ThreeVector(0, 0, 1))
        self.gun.SetParticlePosition(g4.G4ThreeVector(0, 0, 0))

    def GeneratePrimaries(self, event):
        self.gun.GeneratePrimaryVertex(event)


class Exit(g4.G4UserSteppingAction):
    """Kinetic energy of the primary when it reaches the plane z = 8 mm."""

    def __init__(self):
        super().__init__()
        self.energies = []

    def UserSteppingAction(self, step):
        post = step.GetPostStepPoint()
        if (
            step.GetTrack().GetTrackID() == 1
            and post.GetStepStatus() == g4.G4StepStatus.fGeomBoundary
            and abs(post.GetPosition().z - AIR_MM * g4.mm) < 1e-6 * g4.mm
        ):
            self.energies.append(post.GetKineticEnergy() / g4.MeV)
            step.GetTrack().SetTrackStatus(g4.G4TrackStatus.fStopAndKill)


class Actions(g4.G4VUserActionInitialization):
    def Build(self):
        self.gun, self.exit = Gun(), Exit()
        self.SetUserAction(self.gun)
        self.SetUserAction(self.exit)


class Physics(g4.G4VModularPhysicsList):
    def __init__(self):
        super().__init__()
        self.RegisterPhysics(g4.G4EmStandardPhysics_option4())


def astar_residual(E0):
    """CSDA energy left after the air gap, from the ASTAR range table."""
    left = np.interp(E0, *ASTAR_AIR.T) - AIR_MM / 10 * ASTAR_AIR_RHO
    return float(np.interp(left, ASTAR_AIR[:, 1], ASTAR_AIR[:, 0]))


def csda(E, S, E_lo=1e-3):
    """Range (g/cm2) from E_lo (1 keV, the NIST grid start) to E from a dense mass stopping power table."""
    grid = np.geomspace(E_lo, E, 2001)
    return np.trapezoid(1.0 / S(grid), grid)


def main():
    g4.G4Random.setTheSeed(1)
    run = g4.G4RunManagerFactory.CreateRunManager(g4.G4RunManagerType.SerialOnly)
    geometry, physics, actions = Geometry(), Physics(), Actions()
    for init in (geometry, physics, actions):
        run.SetUserInitialization(init)
    g4.G4UImanager.GetUIpointer().ApplyCommand("/process/em/verbose 0")
    run.Initialize()

    print(f"ICRU90 data in use: {g4.G4EmParameters.Instance().UseICRU90Data()}")
    print(f"== 1. {AIR_MM:g} mm of dry air, {EVENTS} alphas per line")
    for name, E0 in ISOTOPES.items():
        actions.exit.energies.clear()
        actions.gun.gun.SetParticleEnergy(E0 * g4.MeV)
        run.BeamOn(EVENTS)
        e = np.array(actions.exit.energies)
        near = astar_residual(E0)
        print(f"{name} {E0:.3f} MeV: Geant4 {e.mean():.4f} (sd {e.std():.4f}, n {e.size}),"
              f" ASTAR {near:.4f} MeV; SiC range"
              f" {1e4 * sp.csda_range_cm('alpha', 'sic', near):.2f} um")  # fmt: skip

    calc = g4.G4EmCalculator()

    def mass_dedx(particle, material, E):
        m = geometry.materials[material]
        f = lambda e: calc.ComputeTotalDEDX(e * g4.MeV, particle, m)  # unrestricted
        S = np.array([f(float(e)) for e in np.atleast_1d(E)]) / m.GetDensity()
        return S / (g4.MeV * g4.cm2 / g4.g)

    alpha = g4.G4Alpha.Definition()
    print("air, alpha total stopping (MeV cm2/g): ASTAR, G4_AIR, air built from elements")
    for E, ref in ASTAR_AIR_S.items():
        S = [mass_dedx(alpha, m, E)[0] for m in ("air", "air_el")]
        print(f"  {E:.3f} {ref:.1f} {S[0]:.2f} {S[1]:.2f}")
    grid = np.linspace(4.0, 5.486, 3001)
    S = mass_dedx(alpha, "air_el", grid)
    loss = np.concatenate([[0.0], np.cumsum(np.diff(grid) * 2 / (S[1:] + S[:-1]))])
    left = np.interp(loss[-1] - AIR_MM / 10 * ASTAR_AIR_RHO, loss, grid)
    print(f"  241Am after the gap with element-built air (CSDA): {left:.4f} MeV")

    print("== 2. total mass stopping power (MeV cm2/g) and CSDA range (from 1 keV) in SiC")
    for m in geometry.materials.values():
        ion = m.GetIonisation().GetMeanExcitationEnergy() / g4.eV
        print(f"  {m.GetName()}: {m.GetDensity() / (g4.g / g4.cm3):.4g} g/cm3, I {ion:.1f} eV")  # fmt: skip
    w = sp.SIC_MASS_FRACTION_SI, sp.SIC_MASS_FRACTION_C
    for name, energies in ENERGIES.items():
        particle = {"alpha": g4.G4Alpha, "proton": g4.G4Proton}[name].Definition()
        nist = lambda E, mat="sic": sp.mass_stopping(name, mat, E, "total")
        geant = lambda E: mass_dedx(particle, "sic", E)
        print(f"{name}: E, NIST Bragg, Geant4 | Geant4/NIST-1 (%): SiC, Si, C, range |"
              " Geant4 SiC / Geant4 Si+C - 1 (%): G4_Si + G4_C, elements")  # fmt: skip
        for E in energies:
            S = {m: mass_dedx(particle, m, E)[0] for m in geometry.materials if "air" not in m}  # fmt: skip
            ref = {m: float(nist(E, k)) for m, k in
                   (("sic", "sic"), ("si", "si"), ("c", "c_amorphous"))}  # fmt: skip
            d = [100 * (S[m] / ref[m] - 1) for m in ref]
            dR = 100 * (csda(E, geant) / csda(E, nist) - 1)
            own = [100 * (S["sic"] / (w[0] * S["si" + k] + w[1] * S["c" + k]) - 1)
                   for k in ("", "_el")]  # fmt: skip
            print(f"  {E:7.3f} {ref['sic']:9.3f} {S['sic']:9.3f} |"
                  f" {d[0]:+6.2f} {d[1]:+6.2f} {d[2]:+6.2f} {dR:+6.2f} | {own[0]:+8.4f} {own[1]:+8.4f}")  # fmt: skip


if __name__ == "__main__":
    main()
