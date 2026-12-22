"""Order of accuracy of the 1D Poisson and drift-diffusion solvers by manufactured
solutions (MMS), for the batched engine (etna.core.batched) and for devsim with ETNA's
production equations (setup_poisson, setup_sic_drift_diffusion, add_generation_to_dd).

A smooth exact state is chosen, the doping (and, for DD, the SIGNED generation) that
makes it exact is derived analytically and fed through the existing inputs: the tabulated
donor profile (one knot per node, so no interpolation error) and the user generation G(x).
The error against the exact state must then fall as h^p over 4 uniform bisections.

Scope: smooth doping, uniform mesh, constant mobility, SRH, ohmic contacts. The
production mesh has a doping step at the junction and is first order there
(docs/VV_REPORT.md section 4.2); this test does not contradict that.

Gates fixed before the first run: Poisson order in [1.8, 2.2], DD order >= 1.8, for every
pair of successive meshes, max norm. Study and numbers: lab/mms/notes/LOG.md.
"""

import uuid
from types import SimpleNamespace

import devsim
import numpy as np
import pytest

from etna.core.analytical import Q
from etna.core.batched.material import EPS, graded_doping, thermal_voltage
from etna.core.batched.poisson import PoissonBatch
from etna.core.batched.transport import ContinuityBatch
from etna.core.charge_collection import add_generation_to_dd
from etna.core.device import donor_table_spec, set_tabulated_doping_profile
from etna.core.devsim_lock import quiet_devsim
from etna.core.drift_diffusion import setup_sic_drift_diffusion
from etna.core.poisson import setup_poisson, solve_equilibrium
from etna.core.sic_material import intrinsic_concentration

CELLS = (40, 80, 160, 320, 640)  # 4 uniform bisections
T = 300.0
V_T = float(thermal_voltage(T))
N_I = float(intrinsic_concentration(T)[0])
L = 10e-4  # cm
MU_N, MU_P = 800.0, 400.0  # cm^2/Vs, constant
TAU = 1e-8  # s: recombination of the same order as the transport terms


def _shape(x):
    """s(x) = sin(pi x/L) + 0.3 sin(2 pi x/L) and its first two derivatives. s = s'' = 0
    at both ends, so the exact state is neutral there, as the ohmic contacts impose."""
    k = np.pi / L
    s = np.sin(k * x) + 0.3 * np.sin(2 * k * x)
    ds = k * (np.cos(k * x) + 0.6 * np.cos(2 * k * x))
    d2s = -(k**2) * (np.sin(k * x) + 1.2 * np.sin(2 * k * x))
    return s, ds, d2s


def poisson_case(x, N0=1e13, amplitude=3.0 * V_T):
    """psi = V_t ln(N0/n_i) + amplitude * s(x), Boltzmann carriers at equilibrium."""
    s, _, d2s = _shape(x)
    psi = V_T * np.log(N0 / N_I) + amplitude * s
    n = N_I * np.exp(psi / V_T)
    p = N_I * np.exp(-psi / V_T)
    donors = n - p - EPS * amplitude * d2s / Q
    return SimpleNamespace(psi=psi, n=n, p=p, donors=donors, G=None, V_cathode=0.0)


def dd_case(x, V_cathode=0.5, N0=1e13, a=0.5):
    """Current-carrying state with n = S(1+w)/(2 mu_n), p = S(1-w)/(2 mu_p), w = 1 - a s.

    One G drives both continuity equations, so Jn + Jp must be constant. With
    S = mu_n n + mu_p p constant that gives psi = V_t w - J x/(q S) in closed form.
    """
    s, ds, d2s = _shape(x)
    S = MU_N * N0
    w, dw, d2w = 1 - a * s, -a * ds, -a * d2s
    slope = V_cathode / L  # -J/(q S)
    n, dn, d2n = S * (1 + w) / (2 * MU_N), S * dw / (2 * MU_N), S * d2w / (2 * MU_N)
    p = S * (1 - w) / (2 * MU_P)
    psi = V_T * np.log(N0 / N_I) + V_T * (w - 1) + slope * x
    dpsi, d2psi = V_T * dw + slope, V_T * d2w
    donors = n - p - EPS * d2psi / Q
    srh = (n * p - N_I**2) / (TAU * (n + N_I) + TAU * (p + N_I))
    G = srh - MU_N * (V_T * d2n - dn * dpsi - n * d2psi)  # U - Jn'/q
    return SimpleNamespace(
        psi=psi, n=n, p=p, donors=donors, G=G, V_cathode=V_cathode, J=-Q * S * slope
    )


def _donor_spec(x, donors):
    return donor_table_spec(L, list(zip(x * 1e4, donors)))


def solve_batched(x, case, tol=1e-10):
    """(psi, n, p) of the batched engine, started from its own neutral guess."""
    donors, acceptors = graded_doping(
        x, 0.0, 0.0, 1.0, 1.0, 1.0, donor_table=_donor_spec(x, case.donors)
    )
    pb = PoissonBatch(x, donors, acceptors, N_I, V_T)
    guess = pb.neutral_guess(V_cathode=case.V_cathode)
    if case.G is None:
        res = pb.solve(guess, tol=tol)
    else:
        cb = ContinuityBatch(pb, MU_N, MU_P, TAU, TAU)
        u = pb.x / L * case.V_cathode  # quasi-Fermi level of the neutral guess
        n0 = N_I * np.exp((guess - u) / V_T)
        res = cb.solve(
            guess,
            V_cathode=case.V_cathode,
            G=case.G,
            n0=n0,
            p0=N_I**2 / n0,
            tol=tol,
            poisson_tol=tol,
            max_iter=2000,
        )
    assert np.all(res.converged)
    return res.psi[0], res.n[0], res.p[0]


def solve_devsim(x, case):
    """(psi, n, p) of devsim: uniform mesh, ETNA's production equations and contacts."""
    name = f"mms_{uuid.uuid4().hex[:8]}"
    mesh, region = f"{name}_mesh", "sic"
    get = lambda model: np.array(
        devsim.get_node_model_values(device=name, region=region, name=model)
    )
    with quiet_devsim():
        devsim.create_1d_mesh(mesh=mesh)
        h = L / (len(x) - 1)
        devsim.add_1d_mesh_line(mesh=mesh, pos=0.0, ps=h, tag="top")
        devsim.add_1d_mesh_line(mesh=mesh, pos=L, ps=h, tag="bot")
        for contact, tag in (("anode", "top"), ("cathode", "bot")):
            devsim.add_1d_contact(mesh=mesh, name=contact, tag=tag, material="metal")
        devsim.add_1d_region(
            mesh=mesh, material="SiC", region=region, tag1="top", tag2="bot"
        )
        devsim.finalize_mesh(mesh=mesh)
        devsim.create_device(mesh=mesh, device=name)
        try:
            np.testing.assert_allclose(get("x"), x, rtol=0, atol=1e-9 * h)
            for key, value in {
                "Permittivity": EPS, "ElectronCharge": Q, "n_i": N_I, "V_t": V_T,
                "n1": N_I, "p1": N_I, "taun": TAU, "taup": TAU, "mu_n": MU_N, "mu_p": MU_P,
            }.items():  # fmt: skip
                devsim.set_parameter(device=name, region=region, name=key, value=value)
            info = {"device_name": name, "region_name": region}
            set_tabulated_doping_profile(
                name, region, 0.0, 0.0, _donor_spec(x, case.donors)
            )
            setup_poisson(info)
            solve_equilibrium(info)
            if case.G is None:
                return (
                    get("Potential"),
                    get("IntrinsicElectrons"),
                    get("IntrinsicHoles"),
                )
            setup_sic_drift_diffusion(info)
            add_generation_to_dd(info, case.G)
            for V in np.linspace(0.0, case.V_cathode, 6):
                devsim.set_parameter(device=name, name="cathode_bias", value=float(V))
                devsim.solve(
                    type="dc",
                    absolute_error=1e10,
                    relative_error=1e-10,
                    maximum_iterations=100,
                )
            return get("Potential"), get("Electrons"), get("Holes")
        finally:
            devsim.delete_device(device=name)
            devsim.delete_mesh(mesh=mesh)


def errors(make_case, solve, cells=CELLS):
    """Max-norm errors, one row per mesh: psi / V_t, n and p over their exact maximum."""
    rows = []
    for m in cells:
        x = np.linspace(0.0, L, m + 1)
        case = make_case(x)
        psi, n, p = solve(x, case)
        rows.append(
            [
                np.abs(psi - case.psi).max() / V_T,
                np.abs(n - case.n).max() / case.n.max(),
                np.abs(p - case.p).max() / case.p.max(),
            ]
        )
    return np.array(rows)


def orders(err):
    return np.log2(err[:-1] / err[1:])


SOLVERS = pytest.mark.parametrize(
    "solve", [solve_batched, solve_devsim], ids=["batched", "devsim"]
)


@SOLVERS
def test_poisson_is_second_order(solve):
    order = orders(errors(poisson_case, solve)[:, 0])
    assert np.all((order >= 1.8) & (order <= 2.2)), order


@SOLVERS
def test_drift_diffusion_is_second_order(solve):
    order = orders(errors(dd_case, solve))  # psi, n, p
    assert np.all(order >= 1.8), order


def test_manufactured_inputs_are_not_trivial():
    """The source changes sign, the donors are positive (the table needs it) and the
    space charge is a real fraction of the doping, so every term is exercised."""
    x = np.linspace(0.0, L, CELLS[-1] + 1)
    dd, po = dd_case(x), poisson_case(x)
    assert dd.G.min() < -0.1 * dd.G.max() < 0
    for case in (dd, po):
        assert case.donors.min() > 0
        rho = case.donors - case.n + case.p
        assert np.abs(rho / case.donors).max() > 0.1
