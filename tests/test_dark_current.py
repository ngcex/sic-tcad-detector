"""Tests for Hurkx TAT dark current model and surface recombination.

Validates field-enhancement physics, component decomposition, and
calibration against the experimental upper bound "< 18 pA up to -60 V" (N_t is fitted
so the model equals it at -60 V, 4 mm2, 300 K: a fit, not a validation).
"""

import numpy as np
import pytest
import devsim

from etna.core.dark_current import (
    create_dark_current_device,
    dark_current_post_anneal,
    dark_current_vs_fluence,
    extract_dark_current_components,
    dark_current_sweep,
    nt_temperature_scale,
    _compute_node_efield,
    _compute_gamma_factors,
)
from etna.core.drift_diffusion import (
    create_dd_device,
    ramp_bias,
)
from etna.core.radiation_damage import get_hardness_factor
from etna.core.constants import K_B_EV
from etna.core.sic_material import SiC4H_Parameters, intrinsic_concentration

# SR-NIEL kappa since 2026-10-20: earlier fluence pins x 0.35 / kappa(62) = same neq fluence
_KS = 0.35 / get_hardness_factor(62.0)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

_device_counter = [0]


def _unique_name(prefix="dc_test"):
    """Generate unique device name to avoid devsim conflicts."""
    _device_counter[0] += 1
    return f"{prefix}_{_device_counter[0]}"


@pytest.fixture
def tat_device_equilibrium():
    """Create a TAT-enabled device at equilibrium (0V)."""
    name = _unique_name("tat_eq")
    dev = create_dark_current_device(device_name=name)
    return dev


@pytest.fixture
def tat_device_reverse():
    """Create a TAT-enabled device ramped to -30V."""
    name = _unique_name("tat_rev")
    dev = create_dark_current_device(device_name=name)
    ramp_bias(dev, V_target=-30.0, contact="anode", V_step=1.0)
    _compute_node_efield(dev["device_name"], dev["region_name"])
    _compute_gamma_factors(dev["device_name"], dev["region_name"])
    return dev


@pytest.fixture
def srh_only_device():
    """Create a standard DD device (SRH only, no TAT)."""
    name = _unique_name("srh_only")
    dev = create_dd_device(device_name=name)
    return dev


# ---------------------------------------------------------------------------
# TestGammaEnhancement
# ---------------------------------------------------------------------------


class TestGammaEnhancement:
    """Hurkx (1992) trap-assisted-tunnelling field enhancement (audit-v7 B-08):
    Gamma = 2 sqrt(3 pi) (F/F_Gamma) exp[(F/F_Gamma)^2], tau -> tau / (1 + Gamma).
    These fail on the pre-2026-10-20 Kt branch (Gamma == 1 below ~4.5 MV/cm,
    discontinuous and < 1 for 1.1 < Kt < 4)."""

    def test_hand_computed_value_and_F_gamma(self):
        from etna.core.dark_current import hurkx_gamma, tat_constants

        params = SiC4H_Parameters()
        c = tat_constants(300.0, 1.0, 3.26, params)
        # F_Gamma = sqrt(24 m_t m0 (kT)^3) / (q hbar), m_t = 0.25, kT = 0.025852 eV
        # (exact k_B / e; 8.617e-5 eV/K until the 2026-12-09 single CODATA k_B: F_Gamma 368782.65 ->
        # 368804.05 V/cm, +5.8e-5)
        kT = K_B_EV * 300.0 * 1.602e-19
        F_g = np.sqrt(24 * 0.25 * 9.109e-31 * kT**3) / (1.602e-19 * 1.0546e-34) / 100
        assert c["F_gamma"] == pytest.approx(F_g, rel=1e-12)
        assert c["F_gamma"] == pytest.approx(3.688e5, rel=1e-3)
        f = 1e5 / F_g
        assert hurkx_gamma(1e5, F_g) == pytest.approx(
            2 * np.sqrt(3 * np.pi) * f * np.exp(f * f), rel=1e-12
        )
        assert hurkx_gamma(1e5, F_g) == pytest.approx(1.792, abs=2e-3)
        # F_Gamma ~ T^1.5
        assert tat_constants(150.0, 1.0, 3.26, params)["F_gamma"] == pytest.approx(
            F_g / 2**1.5, rel=1e-12
        )

    def test_continuous_monotonic_and_vanishing_at_zero_field(self):
        from etna.core.dark_current import hurkx_gamma

        E = np.linspace(0.0, 1.2e6, 20001)
        G = hurkx_gamma(E, 3.688e5)
        assert G[0] == 0.0 and np.all(G >= 0.0)
        assert np.all(np.diff(G) > 0)  # strictly increasing, no jump
        # continuity: on a 60 V/cm grid the relative step stays small above 1e4 V/cm
        m = E[1:-1] > 1e4
        rel = np.diff(G)[1:][m] / G[1:-1][m]
        assert rel.max() < 0.01
        # Hurkx integral a int_0^1 exp(a u - K u^1.5) du vs the closed form (u* < 1)
        from etna.core.dark_current import tat_constants

        c = tat_constants(300.0, 1.0, 3.26, SiC4H_Parameters())
        a = SiC4H_Parameters().E_t / (K_B_EV * 300.0)
        u = np.linspace(0.0, 1.0, 400001)
        # measured (300 K): closed form / integral = 1.30 at 5e4, 1.32 at 1e5, 1.26 at
        # 1.7e5, 1.13 at 3e5, 1.04 at 5e5 V/cm (saddle point improves as Gamma grows)
        for F, ratio in ((5e4, 1.30), (1e5, 1.32), (1.7e5, 1.26), (3e5, 1.13), (5e5, 1.04)):
            K = c["Kt_numerator"] / (c["Kt_denom_const"] * F)
            exact = a * np.trapezoid(np.exp(a * u - K * u**1.5), u)
            assert hurkx_gamma(F, c["F_gamma"]) / exact == pytest.approx(ratio, abs=0.01)
        # sign of the field does not matter
        assert hurkx_gamma(-2e5, 3.688e5) == hurkx_gamma(2e5, 3.688e5)

    def test_validity_limit(self):
        from etna.core.dark_current import tat_constants

        params = SiC4H_Parameters()
        c = tat_constants(300.0, 1.0, 3.26, params)
        # u* = (2 E_t / (3 kT Kt))^2 = 1 at E_hurkx_max
        kT_eV = K_B_EV * 300.0
        Kt = c["Kt_numerator"] / (c["Kt_denom_const"] * c["E_hurkx_max"])
        assert (2 * params.E_t / (3 * kT_eV * Kt)) ** 2 == pytest.approx(1.0, rel=1e-12)
        assert 1e6 < c["E_hurkx_max"] < 1.2e6

    def test_equilibrium_gamma_small(self, tat_device_equilibrium):
        """At 0 V the built-in field gives Gamma of order 1 at the junction and ~0 in
        the neutral regions."""
        dev = tat_device_equilibrium
        Gamma = np.array(
            devsim.get_node_model_values(
                device=dev["device_name"], region=dev["region_name"], name="Gamma_n"
            )
        )
        assert Gamma.min() < 0.05
        assert Gamma.max() < 5.0

    def test_reverse_bias_gamma_is_active(self, tat_device_reverse):
        """At -30 V the depletion field (~1e5 V/cm) gives Gamma ~ 1: the enhancement
        is NOT inert any more (it was identically 1 before 2026-10-20)."""
        from etna.core.dark_current import hurkx_gamma

        dev = tat_device_reverse
        device, region = dev["device_name"], dev["region_name"]
        Gamma = np.array(
            devsim.get_node_model_values(device=device, region=region, name="Gamma_n")
        )
        E = np.array(
            devsim.get_node_model_values(device=device, region=region, name="E_field_node")
        )
        F_g = devsim.get_parameter(device=device, region=region, name="F_gamma_TAT")
        np.testing.assert_allclose(Gamma, hurkx_gamma(E, F_g), rtol=1e-14)
        assert Gamma.max() > 1.0
        Gp = np.array(
            devsim.get_node_model_values(device=device, region=region, name="Gamma_p")
        )
        np.testing.assert_array_equal(Gamma, Gp)


# ---------------------------------------------------------------------------
# TestTATGeneration
# ---------------------------------------------------------------------------


class TestTATGeneration:
    """Test TAT generation rate physics."""

    def test_tat_exceeds_srh_at_reverse_bias(self, srh_only_device):
        """TAT device dark current should be >> SRH-only at -30V."""
        srh_dev = srh_only_device
        ramp_bias(srh_dev, V_target=-30.0, contact="anode", V_step=1.0)
        # Balanced steady-state current: the default devices carry the stack's n+ layer
        # (builder default since 2026-10-17), where the direct cathode current is the
        # 1e19 majority term, round-off ~1e-8 A/cm^2 (it made both currents equal here).
        from etna.core.dark_current import _refresh_and_resolve
        from etna.core.drift_diffusion import extract_steady_state_current

        I_srh = abs(extract_steady_state_current(srh_dev, contact="cathode"))

        tat_dev = create_dark_current_device(device_name=_unique_name("tat_cmp"))
        ramp_bias(tat_dev, V_target=-30.0, contact="anode", V_step=1.0)
        _refresh_and_resolve(tat_dev["device_name"], tat_dev["region_name"])
        I_tat = abs(extract_steady_state_current(tat_dev, contact="cathode"))

        # TAT current should dominate SRH by a large factor
        assert (
            I_tat > 10 * I_srh
        ), f"TAT current ({I_tat:.2e}) should be >> SRH current ({I_srh:.2e})"

    def test_tat_components_exist(self, tat_device_reverse):
        """Component extraction should return non-trivial TAT contribution."""
        dev = tat_device_reverse
        components = extract_dark_current_components(dev)

        # The TAT component (from integration) should be significantly nonzero
        assert abs(components["J_TAT"]) > 0, "J_TAT should be nonzero"
        # I_total from contact should be nonzero
        assert (
            abs(components["I_total"]) > 1e-20
        ), f"I_total should be measurable, got {components['I_total']:.2e}"


# ---------------------------------------------------------------------------
# TestSurfaceRecombination
# ---------------------------------------------------------------------------


class TestSurfaceRecombination:
    """Test surface recombination velocity effects."""

    def test_srv_increases_current(self):
        """Higher SRV should produce larger SRV component."""
        dev_no_srv = create_dark_current_device(
            device_name=_unique_name("no_srv"),
            S_n=0.0,
            S_p=0.0,
        )
        ramp_bias(dev_no_srv, V_target=-30.0, contact="anode", V_step=1.0)
        _compute_node_efield(dev_no_srv["device_name"], dev_no_srv["region_name"])
        _compute_gamma_factors(dev_no_srv["device_name"], dev_no_srv["region_name"])
        comp_no_srv = extract_dark_current_components(dev_no_srv)

        dev_high_srv = create_dark_current_device(
            device_name=_unique_name("high_srv"),
            S_n=1e4,
            S_p=1e4,
        )
        ramp_bias(dev_high_srv, V_target=-30.0, contact="anode", V_step=1.0)
        _compute_node_efield(dev_high_srv["device_name"], dev_high_srv["region_name"])
        _compute_gamma_factors(dev_high_srv["device_name"], dev_high_srv["region_name"])
        comp_high_srv = extract_dark_current_components(dev_high_srv)

        # SRV component should be larger for high SRV
        assert abs(comp_high_srv["I_SRV"]) >= abs(comp_no_srv["I_SRV"]), (
            f"High SRV current ({comp_high_srv['I_SRV']:.2e}) should be >= "
            f"zero SRV current ({comp_no_srv['I_SRV']:.2e})"
        )


# ---------------------------------------------------------------------------
# TestDarkCurrentCalibration
# ---------------------------------------------------------------------------


class TestDarkCurrentCalibration:
    """Test dark current calibration against experimental target."""

    def test_dark_current_matches_calibration_target(self):
        """Leakage on the field-refreshed path matches the calibration target.

        N_t is fitted so that I(300 K, -60 V, 4 mm2) equals the experimental upper
        bound of 18 pA (Photons paper); the model therefore sits AT the bound by
        construction, this is a regression guard on the fit, not a validation.
        The old version of this test refreshed the TAT field after ramp_bias with
        no re-solve (stale path, audit B-01) and accepted anything in 1.8-180 pA.
        """
        dev = create_dark_current_device(device_name=_unique_name("calib"))
        try:
            res = dark_current_sweep(dev, [-30.0, -60.0], area=0.04, V_step=0.5)
        finally:
            devsim.delete_device(device=dev["device_name"])
        I_60 = abs(res["I_total"][-1])
        assert I_60 == pytest.approx(
            18e-12, rel=0.1
        ), f"I(-60 V, 0.04 cm2) = {I_60:.3e} A"
        # Bias shape is the f_depl = min(E/3.5e4, 1) heuristic, not saturation at full
        # depletion: -30 V is lower than -60 V but the same order.
        assert 0.3 * I_60 < abs(res["I_total"][0]) < I_60

    def test_calibration_point_unchanged_by_lag_fix(self):
        """The fitted point (300 K, -60 V, 4 mm2) stays at 17.96 pA within 1 %."""
        dev = create_dark_current_device(device_name=_unique_name("calib_pt"))
        try:
            res = dark_current_sweep(dev, [-60.0], area=0.04, V_step=0.5)
        finally:
            devsim.delete_device(device=dev["device_name"])
        assert abs(res["I_total"][0]) == pytest.approx(17.96e-12, rel=0.01)


class TestDarkCurrentSweepConsistency:
    """dark_current_sweep must not extract currents on a stale (one-step-lagged) field.

    E_field_node/Gamma are frozen node values; the sweep used to refresh them after the
    last solve and extract without re-solving, so J_total came from the previous step's
    f_depl while the U_TAT integral used the new one (4.2 % apart at -10 V).
    """

    @pytest.fixture(scope="class")
    @classmethod
    def swept(cls):
        from etna.core.dark_current import _refresh_and_resolve
        from etna.core.devsim_reset import reset_devsim_fully

        # devsim.solve solves every live device; earlier tests in this file leave theirs.
        reset_devsim_fully(preserve_solver=True)
        dev = create_dark_current_device(device_name=_unique_name("lag"))
        out = {}
        try:
            for V in (-10.0, -60.0):
                res = dark_current_sweep(dev, [V], area=0.04, V_step=0.5)
                # One more refresh + re-solve must not move the current any more.
                _refresh_and_resolve(dev["device_name"], dev["region_name"])
                again = extract_dark_current_components(dev, area=0.04)
                out[V] = (res, again)
        finally:
            devsim.delete_device(device=dev["device_name"])
        return out

    @pytest.mark.parametrize("V", [-10.0, -60.0])
    def test_self_consistent(self, swept, V):
        res, again = swept[V]
        assert again["I_total"] == pytest.approx(res["I_total"][0], rel=1e-6)

    def test_components_close_total_at_full_depletion(self, swept):
        res, _ = swept[-60.0]
        # signed (audit D-03): the components carry the sign of I_total
        vol_sum = res["I_SRH"][0] + res["I_TAT"][0] + res["I_SRV"][0]
        assert res["I_total"][0] > 0 and res["I_TAT"][0] > 0
        assert vol_sum == pytest.approx(res["I_total"][0], rel=0.005)

    def test_components_close_total_below_full_depletion(self, swept):
        """At -10 V (below V_fd ~10.5 V) the volume integral exceeds the terminal current
        by ~0.9 %: carriers generated in the undepleted n- next to the ohmic cathode (no n+
        substrate) and in the p+ (f_depl floor 1e3/3.5e4) leave through the nearest contact.
        That is a property of the model, not solver lag (which made it 4.2 %)."""
        res, _ = swept[-10.0]
        vol_sum = res["I_SRH"][0] + res["I_TAT"][0] + res["I_SRV"][0]
        assert res["I_TAT"][0] > 0
        assert vol_sum == pytest.approx(res["I_total"][0], rel=0.015)


# ---------------------------------------------------------------------------
# TestNtTemperatureScaling (audit C8: N_t(T) generation activation energy)
# ---------------------------------------------------------------------------


class TestNtTemperatureScaling:
    """Effective generation rate N_t must scale with n_i(T) (E_a = E_g/2).

    Fixes audit C8: the dominant dark-current term was temperature-independent,
    giving the wrong activation energy for Z1/2-limited SiC leakage. The
    classical depletion-generation model gives G ∝ n_i(T) ∝ exp(-E_g/2kT).
    """

    def test_scale_is_unity_at_300K(self):
        """At 300K the scale factor must be exactly 1 (keeps the 300 K N_t fit)."""
        assert nt_temperature_scale(300.0) == pytest.approx(1.0, rel=1e-12)

    def test_scale_matches_ni_ratio(self):
        """N_t(T)/N_t(300) must equal n_i(T)/n_i(300) (E_a = E_g/2)."""
        params = SiC4H_Parameters()
        for T in (290.0, 305.0, 313.0, 350.0):
            ni_T = intrinsic_concentration(T, params)[0]
            expected = ni_T / params.n_i_300
            assert nt_temperature_scale(T, params) == pytest.approx(expected, rel=1e-9)

    def test_scale_increases_with_temperature(self):
        """Higher T -> larger generation rate (leakage rises with T)."""
        s290 = nt_temperature_scale(290.0)
        s310 = nt_temperature_scale(310.0)
        assert s310 > s290 > 0.0

    def test_activation_energy_is_half_bandgap(self):
        """Arrhenius slope of N_t(T) should be ~E_g/2 (~1.63 eV for SiC)."""
        k_B = 8.617e-5  # eV/K
        T1, T2 = 300.0, 320.0
        s1 = nt_temperature_scale(T1)
        s2 = nt_temperature_scale(T2)
        # ln(s2/s1) = -(E_a/k)(1/T2 - 1/T1)  =>  E_a = -k ln(s2/s1)/(1/T2-1/T1)
        E_a = -k_B * np.log(s2 / s1) / (1.0 / T2 - 1.0 / T1)
        # E_g/2 ~ 1.63 eV. The apparent Arrhenius slope is slightly HIGHER because
        # n_i carries a T^1.5 prefactor (+~1.5kT ~ 0.04 eV) and E_g(T) decreases
        # with T (Varshni). Expected ~1.63 + 0.04 + curvature ~ 1.67-1.71 eV.
        assert (
            1.55 <= E_a <= 1.75
        ), f"Apparent activation energy {E_a:.3f} eV not ~E_g/2"


# ---------------------------------------------------------------------------
# TestDarkCurrentSweep
# ---------------------------------------------------------------------------


class TestDarkCurrentSweep:
    """Test dark_current_sweep functionality."""

    def test_sweep_returns_components(self):
        """Sweep should return dict with all expected keys."""
        dev = create_dark_current_device(device_name=_unique_name("sweep_keys"))
        result = dark_current_sweep(dev, [-5.0, -10.0], area=0.05, V_step=1.0)

        expected_keys = {
            "voltages",
            "I_total",
            "I_SRH",
            "I_TAT",
            "I_SRV",
            "J_total",
            "J_SRH",
            "J_TAT",
            "J_SRV",
        }
        assert expected_keys.issubset(
            set(result.keys())
        ), f"Missing keys: {expected_keys - set(result.keys())}"

    def test_sweep_voltage_range(self):
        """Returned voltages should match input range."""
        dev = create_dark_current_device(device_name=_unique_name("sweep_vr"))
        V_range = [-5.0, -15.0, -25.0]
        result = dark_current_sweep(dev, V_range, area=0.05, V_step=1.0)

        np.testing.assert_array_almost_equal(
            result["voltages"],
            V_range,
            decimal=6,
            err_msg="Returned voltages should match input range",
        )


# ---------------------------------------------------------------------------
# TestDarkCurrentVsFluence
# ---------------------------------------------------------------------------


class TestDarkCurrentVsFluence:
    """Integration tests for dark_current_vs_fluence() fluence sweep."""

    def test_pristine_baseline_matches_calibration(self):
        """At fluence=0, dark current should match v1.1 calibrated pristine.

        Model gives 15.76 pA at -30 V, 0.04 cm^2 on the default stack (2026-10-18). Accept 5-200 pA.
        """
        result = dark_current_vs_fluence(
            fluence_range=np.array([0.0]),
            V_bias=-30.0,
            area=0.04,
        )
        I_dark = abs(result["I_total"][0])
        assert 5e-12 <= I_dark <= 200e-12, (
            f"Pristine dark current = {I_dark:.2e} A ({I_dark * 1e12:.2f} pA), "
            f"expected 5-200 pA range"
        )

    def test_dark_current_changes_with_fluence(self):
        """Dark current at 1e12 p/cm^2 should differ from pristine."""
        result = dark_current_vs_fluence(
            fluence_range=np.array([0.0, 1e12]),
            V_bias=-30.0,
            area=0.04,
        )
        I_0 = result["I_total"][0]
        I_1 = result["I_total"][1]
        assert not np.isnan(I_0) and not np.isnan(
            I_1
        ), "Both pristine and 1e12 fluence should converge"
        # At 1e12, lifetime degradation produces a small (~0.1%) but real
        # change in dark current because the effective N_t term dominates.
        assert abs(I_1) != pytest.approx(abs(I_0), rel=1e-4, abs=0), (
            f"Dark current should change with fluence: "
            f"I(0)={I_0:.3e}, I(1e12)={I_1:.3e}"
        )

    def test_monotonic_increase_moderate_fluence(self):
        """Dark current does not decrease over a moderate fluence range (to 0.1 %).

        The effective generation G_eff = N_t * f_depl does not depend on the defect
        densities, so fluence only enters through carrier removal (field shape) and the
        negligible SRH term: I(1e10..1e13) changes by < 1 %. After the f_depl lag fix
        (dark_current._refresh_and_resolve) the 1e10 -> 1e11 step is -0.06 %, flat within
        model noise, so strict monotonicity is not a meaningful requirement.
        """
        result = dark_current_vs_fluence(
            fluence_range=np.geomspace(1e10, 1e13, 4),
            V_bias=-30.0,
            area=0.04,
        )
        I_mag = np.abs(result["I_total"])
        # Only check non-NaN values
        valid = ~np.isnan(I_mag)
        I_valid = I_mag[valid]
        if len(I_valid) > 1:
            assert np.all(
                np.diff(I_valid) > -1e-3 * I_valid[:-1]
            ), f"Dark current should not decrease: {I_valid}"
            assert I_valid[-1] > I_valid[0]

    def test_component_decomposition_present(self):
        """Result should contain all component arrays of correct length."""
        fluences = np.array([0.0, 1e11])
        result = dark_current_vs_fluence(
            fluence_range=fluences,
            V_bias=-30.0,
            area=0.04,
        )
        for key in ("I_total", "I_SRH", "I_TAT", "I_SRV"):
            assert key in result, f"Missing key: {key}"
            arr = result[key]
            assert isinstance(arr, np.ndarray), f"{key} should be numpy array"
            assert len(arr) == len(
                fluences
            ), f"{key} length {len(arr)} != fluence length {len(fluences)}"

    def test_delta_j_computed(self):
        """Delta-J should be computed when first fluence is 0.0."""
        result = dark_current_vs_fluence(
            fluence_range=np.array([0.0, 1e12]),
            V_bias=-30.0,
            area=0.04,
        )
        assert "I_baseline" in result, "I_baseline should be in result"
        assert "delta_I" in result, "delta_I should be in result"
        assert result["delta_I"][0] == 0.0, "delta_I[0] should be 0.0"
        assert (
            result["delta_I"][1] != 0.0
        ), f"delta_I[1] should be nonzero, got {result['delta_I'][1]:.3e}"

    def test_extreme_fluence_handled_gracefully(self):
        """Extremely high fluence should not crash; returns finite or NaN.

        Unlike CCE (which injects generation causing solver divergence),
        the dark current model is more robust at extreme fluences because
        the effective generation term N_t dominates.  The test verifies
        graceful handling -- either a valid result or NaN, but no exception.
        """
        result = dark_current_vs_fluence(
            fluence_range=np.array([1e15]),
            V_bias=-30.0,
            area=0.04,
        )
        val = result["I_total"][0]
        assert np.isnan(val) or np.isfinite(
            val
        ), f"Expected NaN or finite at 1e15 fluence, got {val}"


# ---------------------------------------------------------------------------
# TestDarkCurrentPostAnneal (Phase 17, Plan 02)
# ---------------------------------------------------------------------------


class TestDarkCurrentPostAnneal:
    """Integration tests for dark_current_post_anneal()."""

    def test_dark_current_post_anneal_returns_dict(self):
        """dark_current_post_anneal should return dict with expected keys."""
        result = dark_current_post_anneal(
            fluence=1e13 * _KS,
            T_anneal=873.15,  # 600C
            t_anneal=3600.0,  # 1 hour
            V_bias=-30.0,
            area=0.04,
        )
        expected_keys = {
            "I_total",
            "fluence",
            "T_anneal",
            "t_anneal",
            "V_bias",
            "f_Z12",
            "f_EH67",
            "f_EH4",
            "I_SRH",
            "I_TAT",
            "I_SRV",
        }
        assert expected_keys.issubset(
            set(result.keys())
        ), f"Missing keys: {expected_keys - set(result.keys())}"

    def test_dark_current_post_anneal_recovery(self):
        """Post-anneal SRH dark current component should be LOWER than irradiated.

        Annealing recovers lifetimes, reducing SRH generation current.
        The total dark current is dominated by the effective N_t TAT term
        (~1e-10 A) which does not depend on bulk lifetime, so the SRH
        component (~1e-14 A) is the physically relevant indicator of
        annealing recovery for dark current.
        """
        fluence = 1e13 * _KS

        # Damaged dark current (no annealing)
        damaged_result = dark_current_vs_fluence(
            fluence_range=np.array([fluence]),
            V_bias=-30.0,
            area=0.04,
        )
        I_SRH_damaged = abs(damaged_result["I_SRH"][0])

        # Post-anneal dark current at 600C/1h
        anneal_result = dark_current_post_anneal(
            fluence=fluence,
            T_anneal=873.15,
            t_anneal=3600.0,
            V_bias=-30.0,
            area=0.04,
        )
        I_SRH_annealed = abs(anneal_result["I_SRH"])

        assert not np.isnan(I_SRH_damaged), "Damaged I_SRH should not be NaN"
        assert not np.isnan(I_SRH_annealed), "Annealed I_SRH should not be NaN"
        assert I_SRH_annealed < I_SRH_damaged, (
            f"Post-anneal SRH current ({I_SRH_annealed:.3e} A) should be < "
            f"damaged SRH ({I_SRH_damaged:.3e} A) after 600C/1h anneal"
        )

    def test_dark_current_post_anneal_zero_fluence(self):
        """At fluence=0, post-anneal dark current equals pristine."""
        pristine_result = dark_current_vs_fluence(
            fluence_range=np.array([0.0]),
            V_bias=-30.0,
            area=0.04,
        )
        I_pristine = abs(pristine_result["I_total"][0])

        anneal_result = dark_current_post_anneal(
            fluence=0.0,
            T_anneal=1273.15,  # 1000C
            t_anneal=3600.0,
            V_bias=-30.0,
            area=0.04,
        )
        I_annealed = abs(anneal_result["I_total"])

        assert not np.isnan(I_pristine), "Pristine dark current should not be NaN"
        assert not np.isnan(I_annealed), "Annealed dark current should not be NaN"
        # Allow 1% tolerance for numerical differences in device creation
        assert I_annealed == pytest.approx(I_pristine, rel=0.01), (
            f"Zero-fluence post-anneal ({I_annealed:.3e} A) should match "
            f"pristine ({I_pristine:.3e} A)"
        )


def test_sweep_reports_truncation(monkeypatch):
    """A sweep cut short says so: requested vs reached range and truncated=True."""
    import etna.core.dark_current as dc

    info = create_dark_current_device(device_name=_unique_name("trunc"))
    try:
        full = dark_current_sweep(info, np.array([-0.5]), area=0.04)
        assert full["truncated"] is False and full["reached_v_stop"] == -0.5
        real = dc._resolve_self_consistent
        calls = {"n": 0}

        def fail_second(device, region):
            calls["n"] += 1
            if calls["n"] == 2:
                raise devsim.error("synthetic non-convergence")
            return real(device, region)

        monkeypatch.setattr(dc, "_resolve_self_consistent", fail_second)
        cut = dark_current_sweep(info, np.array([-1.0, -1.5, -2.0]), area=0.04)
    finally:
        devsim.delete_device(device=info["device_name"])
    assert cut["truncated"] is True
    assert (cut["requested_v_start"], cut["requested_v_stop"]) == (-1.0, -2.0)
    assert cut["reached_v_stop"] == -1.0 and list(cut["voltages"]) == [-1.0]


def test_run_dark_current_carries_the_truncation_record(monkeypatch):
    import etna.api.simulation as sim
    from etna.api.device import DeviceConfig

    def fake_sweep(device_info, V_range, area):
        return {
            "voltages": np.array([0.0, -10.0]),
            "I_total": np.array([1e-12, 2e-12]),
            "I_SRH": np.zeros(2),
            "I_TAT": np.zeros(2),
            "I_SRV": np.zeros(2),
            "truncated": True,
            "requested_v_start": 0.0,
            "requested_v_stop": -100.0,
            "reached_v_stop": -10.0,
        }

    monkeypatch.setattr(sim, "dark_current_sweep", fake_sweep)
    # the devsim path (the engine never truncates; it is the default inside its box)
    r = sim.run_dark_current(DeviceConfig(), 0.0, -100.0, 3, solver="devsim")
    md = r.metadata
    assert md["truncated"] is True and md["reached_v_stop"] == -10.0
    assert (md["requested_v_start"], md["requested_v_stop"]) == (0.0, -100.0)
