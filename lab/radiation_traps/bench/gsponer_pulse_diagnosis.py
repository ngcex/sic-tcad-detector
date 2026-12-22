"""Why the pulse-mode CCE fails Gsponer et al. (arXiv:2310.02047, Figs. 3-5).

uv run python lab/radiation_traps/bench/gsponer_pulse_diagnosis.py   (~1 min)

Device: 50 um, uniform 1.5e14, reverse bias; `collection="pulse"` internals (1.2 us,
ishikawa2025), default trap preset. Measured values are READ OFF the figures (+-0.03):
alpha (Fig. 3, in air at 8 mm), uniform = 62.4 MeV protons / UV-TCT (Figs. 4, 5).

Printed:
1. the model's dark field, trapping times and capture budget per level;
2. lifetime map: the alpha CCE reachable by ANY constant (tau_n, tau_p) that gives
   the measured uniform CCE, per fluence;
3. the best effective-trapping fit 1/tau = beta * Phi (2 parameters, 8 points at
   1000 V) and its 400 V prediction;
4. the occupancy variants of the preset;
5. HYPOTHESIS, not a model: collection from a depleted width W = sqrt(2 eps V /
   (q g Phi)) only (no trapping), g = 1.43 /cm = the steady-state space charge.

Results and reading: lab/radiation_traps/notes/LOG.md section 7.
"""

from __future__ import annotations

import dataclasses

import numpy as np
from scipy.optimize import least_squares

from etna import DeviceConfig
from etna.api.device import device_kwargs
from etna.core import charge_collection as cc
from etna.core.batched.material import edge_mobilities, thermal_voltage
from etna.core.batched.models_dd import ModelContinuityBatch
from etna.core.batched.poisson import PoissonBatch
from etna.core.generation_profiles import (
    ALPHA_RANGE_SIC_CM,
    alpha_generation_profile,
    csda_range_cm,
)
from etna.core.physics_models import PhysicsModels
from etna.core.radiation_traps import capture_rates, level_table, resolve_traps
from etna.core.stopping_power import alpha_bragg_curve_sic
from etna.core.trap_presets import literature_kinetic, radmanovac_calibrated

FLUENCES = np.array([5e14, 1e15, 5e15, 1e16])  # neq/cm2
MEAS_ALPHA = np.array([0.93, 0.85, 0.40, 0.19])  # Fig. 3, 1000 V
MEAS_UNIFORM = {1000: np.array([0.71, 0.49, 0.17, 0.115]),  # Figs. 4, 5
                400: np.array([0.47, 0.30, 0.11, 0.068])}  # fmt: skip
# MeV left after 8 mm of dry air (NIST ASTAR and Geant4: geant4_stopping.py;
# source window and metal/passivation not included). The 1e15 reverse points of Fig. 3
# do not separate the isotopes; 241Am, the middle line, stands for the source.
E_AIR = {"239Pu": 4.400, "241Am": 4.765, "244Cm": 5.115}
RANGE_AIR = float(csda_range_cm("alpha", "sic", E_AIR["241Am"]))
T_INT = 1.2e-6
UNIFORM = 1.0  # a range far beyond the epi: flat generation


def setup(V_bias, trap_model):
    """Dark state and pulse transport batch of the four fluences at ``V_bias``."""
    kw = device_kwargs(
        DeviceConfig(epi_thickness_um=50.0, doping_profile="uniform", N_D=1.5e14)
    )
    models = PhysicsModels(high_field_mobility="ishikawa2025")
    _, hf = cc._pulse_inputs("pulse", T_INT, models, trap_model, 300.0, kw)
    ref = cc._fluence_reference(kw)
    dark = cc._trap_dark_states(ref, FLUENCES, V_bias, trap_model)
    info, x = ref["info"], ref["x"]
    frozen = PoissonBatch(x, dark["donors"] + dark["rho_trap"], dark["acceptors"],
                          info["n_i"], thermal_voltage(info["T"]))  # fmt: skip
    mu_n, mu_p = edge_mobilities(dark["donors"], dark["acceptors"], info["N_A"],
                                 info["T"], mobility=info["params"].mobility)  # fmt: skip
    cb = ModelContinuityBatch(frozen, mu_n, mu_p, 1.0, 1.0, hf=hf)
    return dict(ref=ref, dark=dark, cb=cb, V=V_bias, model=trap_model)


def cce(s, alpha_range_cm, tau_n, tau_p):
    info, x = s["ref"]["info"], s["ref"]["x"]
    G = cc._alpha_generation_values(info, x, alpha_range_cm, 1e18)
    return cc.pulse_cce(s["cb"], s["dark"]["res"].psi, -s["V"], G, tau_n, tau_p)[0]


def model_taus(s):
    return cc._pulse_taus(s["ref"], s["dark"], s["model"], T_INT)


def main():
    default = resolve_traps("auto", niel_convention="sic-damage")
    s = setup(-1000.0, default)
    x = s["ref"]["x"]
    mid = np.argmin(np.abs(x - 0.5 * x[-1]))
    b = 1  # 1e15

    print("== 1. model state at 1e15 neq, -1000 V (mid epi)")
    E = np.abs(np.diff(s["dark"]["res"].psi[b]) / np.diff(x))
    tn, tp = model_taus(s)
    print(f"field {E[mid]:.2e} V/cm")
    print(f"tau_n {tn[mid, b]:.2e} s, tau_p {tp[mid, b]:.2e} s")
    fl, f = list(cc._dark_occupancies(s["ref"], s["dark"], default))[b]
    for k, row in enumerate(level_table(default)):
        w = np.zeros_like(fl.N_t)  # capture_rates sums the levels: keep one
        w[k] = 1.0
        masked = dataclasses.replace(fl, N_t=fl.N_t * w)
        rn, rp = capture_rates(default, masked, f, 300.0, T_INT)
        print(f"  {row['name']:6s} f {f[k][mid]:.3f}  electron capture {rn[mid]:.2e} /s"
              f"  hole capture {rp[mid]:.2e} /s")  # fmt: skip
    for name, rng in (("alpha 18.4 um", ALPHA_RANGE_SIC_CM),
                      (f"alpha {RANGE_AIR * 1e4:.1f} um", RANGE_AIR),
                      ("uniform", UNIFORM)):  # fmt: skip
        print(f"  CCE {name}: {np.round(cce(s, rng, tn, tp), 3)}")
    for name, E0 in E_AIR.items():
        rng = float(csda_range_cm("alpha", "sic", E0))
        print(f"  CCE {name} after air, {E0} MeV, {rng * 1e4:.2f} um:"
              f" {np.round(cce(s, rng, tn, tp), 4)}")  # fmt: skip
    # the benchmark stretches the 5.486 MeV Bragg curve to the shorter range: the curve
    # computed at 4.765 MeV gives
    depth, dEdx, *_ = alpha_bragg_curve_sic(E_AIR["241Am"])
    x0 = s["ref"]["info"]["junction_pos"]
    G = np.where(x >= x0, np.interp(x - x0, depth, dEdx, right=0.0), 0.0)
    exact = cc.pulse_cce(s["cb"], s["dark"]["res"].psi, 1000.0, G, tn, tp)[0]
    print(f"  CCE 241Am after air, Bragg curve computed at that energy: {np.round(exact, 4)}")
    print(f"  measured alpha {MEAS_ALPHA}, uniform {MEAS_UNIFORM[1000]}")
    s400 = setup(-400.0, default)
    print(f"  CCE uniform at -400 V: {np.round(cce(s400, UNIFORM, *model_taus(s400)), 3)}"
          f" (measured {MEAS_UNIFORM[400]})")  # fmt: skip

    print("== 2. alpha CCE reachable with the measured uniform CCE (+-0.03)")
    taus = np.logspace(-12.5, -7, 45)
    U = np.array([[cce(s, UNIFORM, a, c) for c in taus] for a in taus])
    for name, rng in (("18.4 um", ALPHA_RANGE_SIC_CM), ("in air", RANGE_AIR)):
        A = np.array([[cce(s, rng, a, c) for c in taus] for a in taus])
        for k, F in enumerate(FLUENCES):
            ok = np.abs(U[:, :, k] - MEAS_UNIFORM[1000][k]) <= 0.03
            best = np.where(ok, A[:, :, k], -1.0)
            i, j = np.unravel_index(best.argmax(), best.shape)
            print(f"  {name} {F:.0e}: max alpha {best.max():.3f} at tau_n {taus[i]:.1e}"
                  f" tau_p {taus[j]:.1e} (measured {MEAS_ALPHA[k]})")  # fmt: skip

    print("== 3. effective trapping fit, 1/tau = beta * Phi")

    def both(s_, be, bh):
        t = 1.0 / (be * FLUENCES), 1.0 / (bh * FLUENCES)
        return cce(s_, RANGE_AIR, *t), cce(s_, UNIFORM, *t)

    def residual(p):
        a, u = both(s, *10.0**p)
        return np.concatenate([a - MEAS_ALPHA, u - MEAS_UNIFORM[1000]])

    fit = least_squares(residual, [-6.0, -5.0], diff_step=1e-3)
    be, bh = 10.0**fit.x
    a, u = both(s, be, bh)
    print(
        f"  beta_e {be:.2e}, beta_h {bh:.2e} cm2/s, rms {np.sqrt(np.mean(fit.fun**2)):.3f}"
    )
    print(f"  alpha {np.round(a, 3)}  uniform {np.round(u, 3)}")
    print(f"  uniform at -400 V: {np.round(both(s400, be, bh)[1], 3)}"
          f" (measured {MEAS_UNIFORM[400]})")  # fmt: skip
    print(
        f"  model: beta_e {1 / (tn[mid, b] * 1e15):.2e}, beta_h {1 / (tp[mid, b] * 1e15):.2e}"
    )

    print("== 4. occupancy variants, -1000 V (alpha in air / uniform)")
    variants = {
        "deep acceptor, kinetic": radmanovac_calibrated(
            True, niel_convention="sic-damage"
        ),
        "steady": dataclasses.replace(default, occupancy="steady"),
        "literature, kinetic": literature_kinetic(),
    }
    for name, tm in variants.items():
        v = setup(-1000.0, tm)
        t = model_taus(v)
        Ev = np.abs(np.diff(v["dark"]["res"].psi[b]) / np.diff(x))
        print(f"  {name}: field at mid epi {Ev[mid]:.1e} V/cm, tau_n {t[0][mid, b]:.1e},"
              f" tau_p {t[1][mid, b]:.1e}")  # fmt: skip
        print(
            f"    {np.round(cce(v, RANGE_AIR, *t), 3)} / {np.round(cce(v, UNIFORM, *t), 3)}"
        )

    print("== 5. HYPOTHESIS: depleted width only, g = 1.43 /cm, no trapping")
    L, eps, q = 50e-4, 9.66 * 8.854e-14, 1.602e-19
    xs = np.linspace(0.0, L, 5001)
    G = alpha_generation_profile(xs, alpha_range_cm=RANGE_AIR)
    cum = np.cumsum(G) / G.sum()
    for V in (1000, 400):
        W = np.minimum(np.sqrt(2 * eps * V / (q * 1.43 * FLUENCES)), L)
        print(f"  {V} V: W {np.round(W * 1e4, 1)} um, uniform W/L {np.round(W / L, 3)}"
              f" (measured {MEAS_UNIFORM[V]}), alpha inside W {np.round(np.interp(W, xs, cum), 3)}")  # fmt: skip


if __name__ == "__main__":
    main()
