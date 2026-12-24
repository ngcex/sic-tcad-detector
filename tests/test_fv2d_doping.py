"""Own epi doping in the native 2D structures: graded values and a tabulated profile."""

from __future__ import annotations

import numpy as np
import pytest

from etna.api.device import measured_cv_tabulated_config
from etna.core.device import set_tabulated_doping_profile, donor_table_spec
from etna.core.fv2d import structures as fs
from etna.core.fv2d import workflows as fw
from etna.core.fv2d.devsim_import import mesh_from_builder

BUILDERS = {
    "create_mesa_device": fs.mesa_structure,
    "create_guard_ring_device": fs.guard_ring_structure,
    "create_3d_electrode_device": fs.electrode3d_structure,
}
GRADED = {"N_D_junction": 1e16, "N_D_bulk": 1e15, "L_transition": 2e-4}
TABLE = measured_cv_tabulated_config().donor_table


def _assert_same_doping(dm, nm):
    for f in ("donors", "acceptors", "mun_h", "mun_v", "mup_h", "mup_v"):
        a, b = getattr(dm, f), getattr(nm, f)
        assert np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-300)) < 1e-14, f
    assert np.max(np.abs(dm.net - nm.net) / np.maximum(np.abs(dm.net), 1.0)) < 1e-13


@pytest.mark.parametrize("name", BUILDERS)
def test_own_graded_doping_matches_devsim(name):
    from etna.core import alternative_structures as A

    dm, _ = mesh_from_builder(getattr(A, name), **GRADED)
    _assert_same_doping(dm, fs.build_mesh(BUILDERS[name](**GRADED), dm.xs, dm.ys))


def test_table_doping_matches_devsim_twin():
    """devsim mesa + the 1D/2D builders' own table setter (mobility follows Donors)."""
    from etna.core import alternative_structures as A

    def builder(**kw):
        info = A.create_mesa_device(**kw)
        set_tabulated_doping_profile(
            info["device_name"],
            info["region_name"],
            info["junction_pos"],
            info["N_A_ionized"],
            donor_table_spec(info["epi_thickness_cm"], TABLE),
            coord="y",
        )
        return info

    dm, _ = mesh_from_builder(builder)
    nm = fs.build_mesh(fs.mesa_structure(donor_table=TABLE), dm.xs, dm.ys)
    _assert_same_doping(dm, nm)


def _cce(structure, V=10.0, bisect_depth=False):
    mesh = fs.build_mesh(structure)
    if bisect_depth:
        ys = np.sort(np.r_[mesh.ys, 0.5 * (mesh.ys[1:] + mesh.ys[:-1])])
        mesh = fs.build_mesh(structure, mesh.xs, ys)
    solver = fw.prepared_solver(mesh, {"cathode": V})
    return fw.cce_lateral_scan_fv2d(solver, n_points=3)["cce_values"]


def test_table_sampled_from_the_graded_profile_reproduces_it():
    Nj, Nb, L = 1e16, 1e15, 2.0  # L in um
    depth = np.linspace(0.0, 10.0, 401)
    table = tuple(zip(depth, Nb + (Nj - Nb) * np.exp(-depth / L)))
    a = _cce(fs.mesa_structure(**GRADED))
    b = _cce(fs.mesa_structure(donor_table=table))
    assert np.max(np.abs(a - b)) < 1e-4


@pytest.mark.parametrize(
    "table",
    [
        TABLE,
        # a sharp high-low step mid-epi, the hardest case for the default depth lines
        ((0.0, 1e14), (2.95, 1e14), (3.05, 1e16), (10.0, 1e16)),
    ],
    ids=["measured", "step"],
)
def test_table_cce_is_mesh_converged(table):
    s = fs.mesa_structure(donor_table=table)
    for V in (0.0, 10.0, 50.0):
        assert np.max(np.abs(_cce(s, V) - _cce(s, V, bisect_depth=True))) < 3e-3, V


@pytest.mark.parametrize("builder", BUILDERS.values())
def test_table_metadata_and_validation(builder):
    s = builder(donor_table=TABLE)
    assert s.info["donor_table"] == TABLE
    assert s.info["N_D_junction"] is None and s.info["N_D_bulk"] is None
    assert builder().info["donor_table"] is None
    with pytest.raises(ValueError, match="donor_table"):
        builder(donor_table=TABLE, N_D_bulk=1e15)
    with pytest.raises(ValueError, match="cover the epi"):
        builder(donor_table=TABLE, epi_thickness_cm=60e-4)


def test_table_as_numpy_array():
    for builder in BUILDERS.values():
        s = builder(donor_table=np.array(TABLE))
        assert s.info["donor_table"] == TABLE


@pytest.mark.parametrize(
    "kind,V",
    # guard ring at 50 V: the chord solver is enough there; the low-bias cases are
    # test_guard_ring_light_epi_converges_at_low_bias
    [("mesa", 10.0), ("guard_ring", 50.0), ("electrode3d", 50.0)],
)
def test_page_solve_with_a_table_on_every_structure(kind, V):
    from app.workflows.structures2d import solve_structure

    p = dict(kind=kind, geometry={}, epi_um=10.0, T=300.0, V=V, n=5,
             depth_mesh="graded", doping={"donor_table": TABLE})  # fmt: skip
    r = solve_structure(p)
    assert r["dark_check"][1] < 1e-10
    for s in r["scans"].values():
        cce = s["cce_values"]
        assert np.all(np.isfinite(cce)) and cce.min() > -1e-9 and cce.max() < 1 + 1e-9


@pytest.mark.parametrize(
    "builder,contact,V",
    [(fs.guard_ring_structure, "anode", 50.0), (fs.electrode3d_structure, "cathode", 50.0)],
    ids=["guard_ring", "electrode3d"],
)
def test_table_cce_is_mesh_converged_two_contacts(builder, contact, V):
    def scan(bisect):
        s = builder(donor_table=TABLE)
        mesh = fs.build_mesh(s)
        if bisect:
            ys = np.sort(np.r_[mesh.ys, 0.5 * (mesh.ys[1:] + mesh.ys[:-1])])
            mesh = fs.build_mesh(s, mesh.xs, ys)
        solver = fw.prepared_solver(mesh, {"cathode": V})
        info = mesh.info
        x = np.linspace(0, info["half_width_cm"], 3)
        kw = {}
        if "gap_cm" in info:
            kw["node_sets"] = fw.cut_node_sets(mesh, info["sv_half_width_cm"] + 0.5 * info["gap_cm"])  # fmt: skip
        return fw.cce_lateral_scan_fv2d(solver, contact=contact, x_positions_cm=x, **kw)["cce_values"]  # fmt: skip

    assert np.max(np.abs(scan(False) - scan(True))) < 3e-3


def test_own_graded_mesa_matches_a_devsim_solution():
    """A full devsim solve with own doping, fv2d on the same mesh."""
    from etna.core.alternative_structures import create_mesa_device
    from etna.core.charge_collection_2d import cce_lateral_scan
    from etna.core.devsim_reset import delete_device_and_mesh
    from etna.core.drift_diffusion import ramp_bias, setup_sic_drift_diffusion
    from etna.core.poisson import setup_poisson, solve_equilibrium

    info = create_mesa_device(
        device_name="own_doping_mesa", pillar_half_width_um=10.0, **GRADED
    )
    try:
        setup_poisson(info)
        solve_equilibrium(info)
        setup_sic_drift_diffusion(info)
        ramp_bias(info, V_target=4.0, contact="cathode", V_step=1.0, V_step_max=2.0)
        ref = cce_lateral_scan(info, n_points=3)
        fv = cce_lateral_scan(info, n_points=3, engine="fv2d")
    finally:
        delete_device_and_mesh(info["device_name"])
    assert np.max(np.abs(fv["cce_values"] - ref["cce_values"])) < 1e-8


# Guard ring with light, steep epi below ~100 V: the pocket between pad and ring is cut
# off from the cathode, the dark-state chord corrections diverge there and the solver
# falls back to Gummel iterations finished by a coupled Newton (fv2d/solver.py,
# _solve_coupled).
@pytest.mark.parametrize(
    "V,anode,ring",
    [
        (5.0, [0.973546, 0.837373, 0.002533], [0.0, 0.134513, 0.969670]),
        (10.0, [0.976936, 0.844976, 0.001590], [0.0, 0.131163, 0.974634]),
    ],
)
def test_guard_ring_light_epi_converges_at_low_bias(V, anode, ring):
    mesh = fs.build_mesh(fs.guard_ring_structure(donor_table=TABLE))
    solver = fw.prepared_solver(mesh, {"cathode": V})
    info = mesh.info
    ns = fw.cut_node_sets(mesh, info["sv_half_width_cm"] + 0.5 * info["gap_cm"])
    # centre, near the gap (charge shared between pad and ring), far edge of the ring
    x = info["total_half_width_cm"] * np.array([0.0, 0.85, 1.0])
    scans = {
        c: fw.cce_lateral_scan_fv2d(
            solver, contact=c, node_sets=ns, x_positions_cm=x
        )["cce_values"]
        for c in ("anode", "guard_ring_anode", "cathode")
    }
    np.testing.assert_allclose(scans["anode"], anode, atol=2e-6)
    np.testing.assert_allclose(scans["guard_ring_anode"], ring, atol=2e-6)
    # charge conservation: what the two p+ contacts collect is what the cathode collects
    total = scans["anode"] + scans["guard_ring_anode"]
    np.testing.assert_allclose(total, scans["cathode"], atol=1e-6)


def test_guard_ring_floating_pocket_is_reported_not_iterated_forever():
    """Stripe 12 um from the gap, extreme profile at 10 V: the pocket level is fixed by
    nothing above round-off. The scan returns, flags the position and conserves charge;
    a position that converges keeps noise 0."""
    mesh = fs.build_mesh(
        fs.guard_ring_structure(N_D_junction=1e16, N_D_bulk=1e13, L_transition=0.5e-4)
    )
    solver = fw.prepared_solver(mesh, {"cathode": 10.0})
    info = mesh.info
    ns = fw.cut_node_sets(mesh, info["sv_half_width_cm"] + 0.5 * info["gap_cm"])
    x = info["total_half_width_cm"] * np.array([0.65, 1.0])
    scans = {
        c: fw.cce_lateral_scan_fv2d(solver, contact=c, node_sets=ns, x_positions_cm=x)
        for c in ("anode", "guard_ring_anode", "cathode")
    }
    noise = scans["anode"]["current_noise"]
    assert 0 < noise[0] < 1e-5 and noise[1] == 0
    total = scans["anode"]["cce_raw"] + scans["guard_ring_anode"]["cce_raw"]
    np.testing.assert_allclose(total, scans["cathode"]["cce_raw"], atol=1e-12)
    # the flagged position is uncertain by about 1e-5 (more than its reported noise)
    assert abs(scans["anode"]["cce_raw"][0] - 0.99488) < 2e-5


def test_same_generations_are_solved_once_per_bias():
    """The guard-ring page reads two contacts from the same solutions."""
    solver = fw.prepared_solver(fs.build_mesh(fs.mesa_structure()), {"cathode": 10.0})
    G = fw.alpha_stripe_generation_fv2d(solver.mesh, 0.0)[None]
    (first,), _ = solver.solve_generation(G)
    (again,), _ = solver.solve_generation(G.copy())
    assert again is first
    (other,), _ = solver.solve_generation(2.0 * G)
    assert other is not first
    solver.set_bias({"cathode": 20.0})
    (moved,), _ = solver.solve_generation(G)
    assert moved is not first and np.max(np.abs(moved.u - first.u)) > 1.0
