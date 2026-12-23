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
