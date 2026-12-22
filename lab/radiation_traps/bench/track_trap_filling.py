"""Does the dense alpha track saturate the finite number of radiation traps?

uv run python lab/radiation_traps/bench/track_trap_filling.py   (~15 s)

HYPOTHESIS (no literature behind it): the pulse model (``pulse_cce``) gives every carrier
the same capture rate N_t sigma v, i.e. unlimited traps. One alpha makes ~4e8 pairs/cm;
if its column holds fewer EH4 traps than that, they fill and the rest of the electrons
pass, which could put the alpha CCE above the uniform one (the measured order at
<= 1e15 neq, arXiv:2310.02047 and arXiv:2210.08570).

Model. Same dark field, traps, cross sections and transport as
gsponer_pulse_diagnosis.py; only the trap count is finite. A trap at (x, r) sees
d n_t/dt = c (N - n_t) n, so its final filling depends on the time-integrated density
only: n_t = N [1 - exp(-c int n dt)]. With T(x) = the integral over time and over the
cross-section of n for ONE event (s/cm; the steady solve of ``pulse_cce`` with G in
pairs/cm) and a Gaussian column of variance s^2 per axis, the capture rate of a level is
the dilute one times
    S(A) = Ein(A) / A,   A = c T / (2 pi s^2),   Ein(A) = E1(A) + ln A + gamma,
and tau(x) and T(x) are iterated to a fixed point. S -> 1 for s -> infinity.

Column width, from physics, NOT fitted:
    nominal  s^2 = s0^2 + 2 D t(x), D = V_t mu_low-field, t(x) = mean drift age of the
             carriers passing x (the model's own mu(E) E), s0 = 35 nm (the repo's
             default gaussian(50 nm) track core).
    Coulomb  the same plus the lateral expansion of a line of like charge (all pairs/range,
             separated from t = 0, velocity-saturated): an UPPER bound on the width.
Diffusion alone is the narrow, i.e. favourable, side for a separated packet; while
electrons and holes still overlap the ambipolar D is the narrow side.

Cross-check without the Gaussian assumption (``march``): the time-integrated flux F(x, r)
marched along the drift with the same D, EH4 (electrons) and EH6/7 (holes) only,
    dF/dx = (D / v) lap_r F + G - N [1 - exp(-c F / v)].
Added after the first run (which failed G1 by 0.017 at 1e15); it does not set the verdict.

Gates, fixed before the first run, judged on the NOMINAL width only:
    G1  alpha >= uniform at 5e14 and at 1e15;
    G2  rms <= 0.06 on the eight Gsponer points at 1000 V.
"uniform" = dilute limit (the existing pulse CCE). Another width that passes is not a pass.

Results and reading: lab/radiation_traps/notes/LOG.md section 11.
"""

from __future__ import annotations

import dataclasses

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import exp1

from etna.core import charge_collection as cc
from etna.core.batched.material import thermal_voltage
from etna.core.batched.models_dd import edge_mobility_kernel
from etna.core.generation_profiles import E_PAIR_SIC_EV
from etna.core.radiation_traps import capture_rates, level_table, resolve_traps
from etna.core.stopping_power import linear_stopping
from gsponer_pulse_diagnosis import (
    E_AIR,
    FLUENCES,
    MEAS_ALPHA,
    MEAS_UNIFORM,
    RANGE_AIR,
    T_INT,
    UNIFORM,
    cce,
    model_taus,
    setup,
)

PAIRS_ALPHA = E_AIR["241Am"] * 1e6 / E_PAIR_SIC_EV
S0 = 50e-7 / np.sqrt(2.0)  # cm, per axis: exp(-r^2/w^2) with w = 50 nm
Q, EPS = 1.602e-19, 9.66 * 8.854e-14
MEAS_U = MEAS_UNIFORM[1000]


def sat_gauss(A):
    """Mean of (1 - exp(-A g)) / A over a Gaussian column; 1 for A -> 0."""
    A = np.maximum(A, 1e-12)
    small = 1.0 - A / 4.0 + A**2 / 18.0
    return np.where(
        A < 1e-3, small, (exp1(np.maximum(A, 1e-3)) + np.log(A) + np.euler_gamma) / A
    )


def sat_tophat(A):
    """The same for a uniform disc of equal variance (radius 2 s: A is halved)."""
    A = np.maximum(A / 2.0, 1e-12)
    return -np.expm1(-A) / A


class Track:
    """Finite-trap pulse CCE of one event on the dark state ``s`` (setup)."""

    def __init__(self, s, trap_model):
        self.s, self.cb = s, s["cb"]
        self.x, self.info = s["ref"]["x"], s["ref"]["info"]
        self.psi_T = np.ascontiguousarray(s["dark"]["res"].psi.T, dtype=float)
        self.cb.update_fields(self.psi_T)
        self.shape = self.psi_T.shape
        self.V_t = float(thermal_voltage(self.info["T"]))
        self.mid = np.argmin(np.abs(self.x - 0.5 * self.x[-1]))
        self.names = [r["name"] for r in level_table(trap_model)]
        self._levels(trap_model)
        self._ages()

    def _levels(self, model):
        """Dilute rates (L, N, B) per level and carrier, capture coefficients c
        (cm3/s), and the two electron-hole coupling rates of the bound."""
        T, B = float(self.info["T"]), self.shape[1]
        rows = level_table(model)
        states = list(cc._dark_occupancies(self.s["ref"], self.s["dark"], model))
        self.rate = np.zeros((2, len(rows), *self.shape))
        self.flip = np.zeros_like(self.rate)  # rate if every trap had changed state
        self.c = np.zeros((2, len(rows)))
        for k in range(len(rows)):
            for b, (fl, f) in enumerate(states):
                w = np.zeros_like(fl.N_t)
                w[k] = 1.0
                one = dataclasses.replace(fl, N_t=fl.N_t * w)
                self.rate[:, k, :, b] = capture_rates(model, one, f, T, T_INT)
                if rows[k]["pair"] == -1:
                    self.flip[:, k, :, b] = capture_rates(model, one, 1.0 - f, T, T_INT)
            unit = dataclasses.replace(fl, N_t=w)  # 1 cm^-3 of level k only
            half = np.full_like(f, 0.5)
            if rows[k]["pair"] == -1:
                self.c[:, k] = [
                    2 * r[self.mid] for r in capture_rates(model, unit, half, T)
                ]
            else:  # two-level row: sigma ratio to a single level of the same table
                ref = next(i for i, r in enumerate(rows) if r["pair"] == -1)
                w1 = np.zeros_like(fl.N_t)
                w1[ref] = 1.0
                base = capture_rates(model, dataclasses.replace(fl, N_t=w1), half, T)
                for i, key in enumerate(("sigma_n", "sigma_p")):
                    self.c[i, k] = 2 * base[i][self.mid] * rows[k][key] / rows[ref][key]
        tau = model_taus(self.s)
        self.tau_dilute = tau
        self.rate0 = np.array([1.0 / t for t in tau]) - self.rate.sum(axis=1)
        self.B = B

    def _ages(self):
        """Cumulative drift time (N, B) of electrons (+x) and holes (-x)."""
        h = np.diff(self.x)[:, None]
        E = np.maximum(np.abs(np.diff(self.psi_T, axis=0)) / h, 1.0)
        self.E = E
        self.cum = []
        for mu in (self.cb.mu_n, self.cb.mu_p):
            t = np.vstack(
                [np.zeros((1, self.shape[1])), np.cumsum(h / (mu * E), axis=0)]
            )
            self.cum.append(t)

    def generation(self, range_cm, pairs):
        G = cc._alpha_generation_values(self.info, self.x, range_cm, 1.0)
        return G * pairs / np.trapezoid(G, self.x)

    def ages(self, G):
        """Generation-weighted mean drift age (s) of the carriers passing each node."""
        w = G * np.gradient(self.x)
        out = []
        for t, d in zip(self.cum, (1, -1)):
            wd, td = w[::d, None], t[::d]
            num = np.cumsum(wd * td, axis=0)
            den = np.cumsum(np.broadcast_to(wd, td.shape), axis=0)
            age = np.abs(td - num / np.maximum(den, 1e-300))
            out.append(np.where(den > 0, age, 0.0)[::d])
        return out

    def widths(self, G, mode="diffusion", scale=1.0, s0=S0, line=None):
        """s(x) (cm) of the electron and hole columns, two (N, B) arrays."""
        mu = np.array([self.cb.mu0_n[self.mid, 0], self.cb.mu0_p[self.mid, 0]])
        D = self.V_t * mu
        if mode == "ambipolar":
            D = np.full(2, 2 * D[0] * D[1] / D.sum())
        out = []
        for i, age in enumerate(self.ages(G)):
            if mode == "coulomb":
                s = np.empty(self.shape)
                for b in range(self.B):
                    s[:, b] = self._coulomb(i, b, age[:, b], D[i], mu[i], s0, line)
            else:
                s = np.sqrt(s0**2 + 2 * D[i] * age)
            out.append(scale * s)
        return out

    def _coulomb(self, i, b, age, D, mu0, s0, line):
        """s(age): d(s^2)/dt = 2 D + R v_r at the edge R = 2 s of a uniform disc."""
        t = np.concatenate([[0.0], np.geomspace(1e-16, max(age.max(), 1e-15), 2000)])
        hf = self.cb.hf[2 * i : 2 * i + 2]
        Ex = self.E[self.mid, b]
        s2 = np.empty(t.size)
        s2[0] = s0**2
        for k in range(t.size - 1):
            R = 2 * np.sqrt(s2[k])
            Er = Q * line / (2 * np.pi * EPS * R)
            mu = edge_mobility_kernel(np.array([[mu0]]), np.array([[np.hypot(Er, Ex)]]),
                                      hf[0][:1], hf[1][:1])[0, 0]  # fmt: skip
            # uniform disc: s = R / 2, d(s^2)/dt = R v_r / 2
            s2[k + 1] = s2[k] + (t[k + 1] - t[k]) * (2 * D + 0.5 * R * mu * Er)
        return np.sqrt(np.interp(age, t, s2))

    def integrated(self, which, G, tau):
        """T(x), s/cm: time- and area-integrated carrier density of one event."""
        N, B = self.shape
        zero = (np.zeros(B), np.zeros(B))
        G_T = np.ascontiguousarray(np.broadcast_to(G[:, None], (N, B)))
        out = self.cb._solve_carrier(self.psi_T, np.ones((N, B)), which, G_T, tau, zero)
        return np.maximum(out, 0.0)

    def solve(self, G, s, sat=sat_gauss, coupling=False, tol=1e-8, max_iter=500):
        """(cce (B,), info) at the fixed point of the saturated capture rates."""
        tau = [np.array(t) for t in self.tau_dilute]
        for it in range(max_iter):
            T = [self.integrated(c, G, tau[i]) for i, c in enumerate("np")]
            A = [
                self.c[i][:, None, None] * T[i] / (2 * np.pi * s[i] ** 2)
                for i in (0, 1)
            ]
            rate = [
                self.rate0[i] + (self.rate[i] * sat(A[i])).sum(axis=0) for i in (0, 1)
            ]
            if coupling:
                # bound: every trap that has flipped anywhere in the column has flipped
                # everywhere (its core value) from t = 0 and captures the other carrier;
                # each such capture frees the trap for one more of the first carrier
                for i, j in ((0, 1), (1, 0)):
                    extra = (self.flip[j] * -np.expm1(-A[i])).sum(axis=0)
                    rate[j] = rate[j] + extra
                    rate[i] = rate[i] + extra * T[j] / np.maximum(T[i], 1e-300)
            new = [1.0 / r for r in rate]
            err = max(np.max(np.abs(np.log(new[i] / tau[i]))) for i in (0, 1))
            tau = [np.sqrt(new[i] * tau[i]) for i in (0, 1)]
            if err < tol:
                break
        Q_c, ok = cc.pulse_cce(
            self.cb, self.s["dark"]["res"].psi, -self.s["V"], G, *tau
        )
        if not np.all(ok):
            raise RuntimeError("pulse_cce did not converge")
        return Q_c, dict(err=err, iterations=it + 1, T=T, A=A, tau=tau)


def march(t, G, dx=0.05e-4, n_r=90, saturate=True, ambipolar=False):
    """CCE (B,) of the event with radial diffusion solved on (x, r) (module docstring)."""
    r = np.concatenate([[0.0], np.geomspace(3e-7, 40e-4, n_r)])  # ring faces
    area = np.pi * np.diff(r**2)
    rc = 0.5 * (r[1:] + r[:-1])
    g = 2 * np.pi * r[1:-1] / np.diff(rc)
    core = np.exp(-(r[:-1] ** 2) / (2 * S0**2)) - np.exp(-(r[1:] ** 2) / (2 * S0**2))
    xj, L = t.info["junction_pos"], t.x[-1]
    edges = np.linspace(xj, L, int(round((L - xj) / dx)) + 1)
    xc, h = 0.5 * (edges[1:] + edges[:-1]), np.diff(edges)
    xm = 0.5 * (t.x[1:] + t.x[:-1])
    cumG = np.concatenate([[0.0], np.cumsum(np.diff(t.x) * 0.5 * (G[1:] + G[:-1]))])
    pairs = np.diff(np.interp(edges, t.x, cumG))
    E_w, _ = cc.weighting_field(t.cb.pb, t.s["dark"]["res"].psi, -t.s["V"])
    out = np.zeros(t.B)
    levels = (t.names.index("EH4"), t.names.index("EH6/7"))
    mus = (t.cb.mu_n, t.cb.mu_p)
    mu0 = (t.cb.mu0_n[t.mid, 0], t.cb.mu0_p[t.mid, 0])
    if ambipolar:
        mu0 = (2 * mu0[0] * mu0[1] / sum(mu0),) * 2
    for b in range(t.B):
        Ew = np.interp(xc, xm, E_w[:, b])
        for i, d in enumerate((1, -1)):
            c, D = t.c[i, levels[i]], t.V_t * mu0[i]
            N = np.interp(xc, t.x, t.rate[i, levels[i], :, b]) / c
            v = np.interp(xc, xm, mus[i][:, b] * t.E[:, b])
            F = np.zeros(area.size)
            for k in range(xc.size)[::d]:
                before = F @ area
                F = F + pairs[k] * core / area
                w = D / v[k] * h[k] * g
                diag = area.copy()
                diag[:-1] += w
                diag[1:] += w
                band = np.array([np.r_[0.0, -w], diag, np.r_[-w, 0.0]])
                F = np.maximum(solve_banded((1, 1), band, F * area), 0.0)
                y, K = c * F / v[k], np.exp(-c * N[k] * h[k] / v[k])
                F = (
                    (y + np.log(K + (1.0 - K) * np.exp(-y)) if saturate else y * K)
                    * v[k]
                    / c
                )
                out[b] += 0.5 * (before + F @ area) * Ew[k] * h[k]
    return out / pairs.sum()


def score(alpha, uniform):
    r = np.concatenate([alpha - MEAS_ALPHA, uniform - MEAS_U])
    g1 = bool(np.all(alpha[:2] >= uniform[:2]))
    return g1, float(np.sqrt(np.mean(r**2)))


def main():
    model = resolve_traps("auto", niel_convention="sic-damage")
    s = setup(-1000.0, model)
    t = Track(s, model)
    x, um = t.x, 1e4
    G = t.generation(RANGE_AIR, PAIRS_ALPHA)
    line = PAIRS_ALPHA / RANGE_AIR
    uniform = cce(s, UNIFORM, *model_taus(s))
    dilute = cce(s, RANGE_AIR, *model_taus(s))
    eh4 = t.names.index("EH4")
    N_eh4 = t.rate[0, eh4, t.mid] / t.c[0, eh4]

    print("== 1. orders of magnitude")
    print(
        f"pairs {PAIRS_ALPHA:.2e}, mean line density {line:.2e} /cm, mesh {x.size} nodes"
    )
    print(f"c_n(EH4) {t.c[0, eh4]:.2e} cm3/s, empty EH4 {N_eh4} cm^-3")
    print(f"radius of the column with as many EH4 as pairs: "
          f"{np.round(um * np.sqrt(line / (np.pi * N_eh4)), 2)} um")  # fmt: skip
    print(
        f"mobility n/p {t.cb.mu0_n[t.mid, 0]:.0f} / {t.cb.mu0_p[t.mid, 0]:.0f} cm2/Vs"
    )
    for mode in ("diffusion", "ambipolar", "coulomb"):
        w = t.widths(G, mode, line=line)
        row = [
            round(float(um * np.interp(d * 1e-4, x, w[0][:, 1])), 2)
            for d in (5, 10, 15, 30, 50)
        ]
        print(f"  electron s at 5/10/15/30/50 um, 1e15, {mode}: {row} um")

    print("== 2. limits")
    big = [np.full(t.shape, 1.0)] * 2
    lim, _ = t.solve(G, big)
    print(f"  s = 1 cm: {np.round(lim, 4)}, pulse_cce {np.round(dilute, 4)}")
    assert np.allclose(lim, dilute, atol=2e-4)
    top, _ = t.solve(G, [np.full(t.shape, 1e-9)] * 2)
    print(
        f"  s -> 0 (no radiation trap captures, ceiling of the mechanism): {np.round(top, 3)}"
    )

    def show(name, a, u=uniform, info=None):
        g1, rms = score(a, u)
        it = (
            ""
            if info is None
            else f"  (residual {info['err']:.0e}, {info['iterations']} it)"
        )
        print(f"  {name:34s} {np.round(a, 3)}  G1 {str(g1):5s} rms {rms:.3f}{it}")
        return g1, rms

    print("== 3. alpha CCE at 1000 V, 5e14 / 1e15 / 5e15 / 1e16")
    print(f"  measured alpha {MEAS_ALPHA}, uniform {MEAS_U}")
    print(f"  model uniform {np.round(uniform, 3)}")
    show("dilute (today's model)", dilute)
    nominal = t.widths(G)
    a_nom, info = t.solve(G, nominal)
    verdict = show("NOMINAL diffusion", a_nom, info=info)
    f_core = -np.expm1(-info["A"][0][eh4])
    print(f"    EH4 filling on the axis at 10 / 30 um: "
          f"{np.round([[np.interp(d * 1e-4, x, f_core[:, b]) for d in (10, 30)] for b in range(t.B)], 3).tolist()}")  # fmt: skip
    share = [np.trapezoid(info["T"][0][:, b] * t.rate[0, :, :, b] * sat_gauss(info["A"][0][:, :, b]), x, axis=1)
             / PAIRS_ALPHA for b in range(t.B)]  # fmt: skip
    for b, F in enumerate(FLUENCES):
        print(f"    {F:.0e}: electrons lost per level (fraction of pairs) "
              + ", ".join(f"{n} {v:.3f}" for n, v in zip(t.names, share[b])))  # fmt: skip

    print("== 4. sensitivity to the width (not used for the verdict)")
    for k in (0.25, 0.5, 2.0, 3.0, 5.0, 10.0):
        show(f"diffusion x {k}", *t.solve(G, t.widths(G, scale=k))[:1])
    show("ambipolar D", t.solve(G, t.widths(G, "ambipolar"))[0])
    show("top-hat column", t.solve(G, nominal, sat=sat_tophat)[0])
    for s0 in (10e-7, 200e-7):
        show(f"s0 = {s0 * 1e7:.0f} nm", t.solve(G, t.widths(G, s0=s0))[0])
    show(
        "Coulomb expansion (upper bound)",
        t.solve(G, t.widths(G, "coulomb", line=line))[0],
    )
    for r in (0.1, 0.3, 1.0, 3.0, 10.0):
        show(f"constant s = {r} um", t.solve(G, [np.full(t.shape, r * 1e-4)] * 2)[0])

    print("== 5. electron-hole coupling through the traps (upper bound of the loss)")
    show("nominal + coupling", *t.solve(G, nominal, coupling=True)[:1])

    amb = t.widths(G, "ambipolar")
    show("ambipolar D + coupling", t.solve(G, amb, coupling=True)[0])
    print("== 5b. radial diffusion solved instead of the Gaussian column (cross-check)")
    show("march, unlimited traps", march(t, G, saturate=False))
    show("march", march(t, G))
    show("march, dx / 2, 1.5x rings", march(t, G, dx=0.025e-4, n_r=135))

    show("march, ambipolar D", march(t, G, ambipolar=True))

    print("== 6. is the 'uniform' reference dilute? 62.4 MeV proton track, same model")
    lp = float(linear_stopping("proton", "sic", 62.4)) * 1e6 / E_PAIR_SIC_EV
    length = x[-1] - t.info["junction_pos"]
    Gp = t.generation(UNIFORM, lp * length)
    up, _ = t.solve(Gp, t.widths(Gp))
    print(
        f"  line density {lp:.2e} /cm: {np.round(up, 3)} (dilute {np.round(uniform, 3)})"
    )
    show("nominal alpha + proton track", a_nom, up)

    print("== VERDICT (nominal width, gates fixed in advance)")
    print(f"  G1 alpha >= uniform at 5e14 and 1e15: {'PASS' if verdict[0] else 'FAIL'}")
    print(
        f"  G2 rms {verdict[1]:.3f} <= 0.06: {'PASS' if verdict[1] <= 0.06 else 'FAIL'}"
    )


if __name__ == "__main__":
    main()
