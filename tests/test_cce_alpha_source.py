"""run_cce / compare_cce with the alpha energy that arrives at the SiC surface."""

import dataclasses

import numpy as np
import pytest

import etna
import etna.api.simulation as sim
import etna.measurements as M
from etna import DeviceConfig
from etna.core.generation_profiles import (
    ALPHA_RANGE_SIC_CM,
    E_PAIR_SIC_EV,
    arriving_alpha_profile,
)
from etna.core.stopping_power import csda_range_cm, residual_energy_MeV
from etna.measurements.cce import CCE_LIMITS, CCE_SOURCE

# scripts/geant4_alpha_source.py with its defaults (241Am, 8 mm of air, bare SiC, 1e4
# alphas, seed 1; Geant4 11.5): mean arriving energy and energy-weighted mean depth.
G4_MEAN_MEV = 4.7576
G4_CENTROID_UM = 8.340
BIAS = dict(v_start=0.0, v_stop=-30.0, n_points=4)


def fine_profile(E, dead_um=0.0):
    x = np.linspace(0.0, 40e-4, 40001)
    return x, arriving_alpha_profile(x, E, dead_um * 1e-4)


def test_table_range_at_am241_is_the_default_range():
    assert csda_range_cm("alpha", "sic", 5.486) == pytest.approx(
        ALPHA_RANGE_SIC_CM, rel=5e-3
    )


@pytest.mark.parametrize("E, dead_um", [(5.486, 0.0), (4.76, 0.5), (3.0, 2.0)])
def test_generated_energy_is_arriving_minus_dead_layer_loss(E, dead_um):
    x, G = fine_profile(E, dead_um)
    expected = residual_energy_MeV("alpha", "sic", E, dead_um * 1e-4)
    assert np.trapezoid(G, x) * E_PAIR_SIC_EV / 1e6 == pytest.approx(expected, rel=1e-3)


def test_deposition_centroid_matches_geant4_through_8_mm_of_air():
    x, G = fine_profile(G4_MEAN_MEV)
    centroid_um = np.trapezoid(x * G, x) / np.trapezoid(G, x) * 1e4
    assert centroid_um == pytest.approx(G4_CENTROID_UM, rel=0.03)


def test_engine_and_devsim_use_the_same_source():
    cfg = DeviceConfig()
    src = dict(alpha_energy_MeV=3.0, dead_layer_um=0.5)
    eng = etna.run_cce(cfg, **BIAS, **src)
    dev = sim._run_cce_devsim(cfg, np.linspace(0.0, -30.0, 4), **src)
    assert eng.metadata["solver"] == "batched" and dev.metadata["solver"] == "devsim"
    np.testing.assert_allclose(eng.y, dev.y, atol=1e-5)
    assert eng.metadata["I_generated"] == pytest.approx(
        dev.metadata["I_generated"], rel=1e-9
    )
    default = etna.run_cce(cfg, **BIAS)
    assert np.max(np.abs(eng.y - default.y)) > 1e-3
    assert "alpha_energy_MeV" not in default.metadata


def test_devsim_fallback_keeps_the_source(monkeypatch):
    seen = {}

    def fake(config, bias, **source):
        seen.update(source)
        raise RuntimeError("stop")

    monkeypatch.setattr(sim, "_run_cce_devsim", fake)
    outside = DeviceConfig(T=500.0)
    with pytest.raises(RuntimeError, match="stop"):
        etna.run_cce(outside, **BIAS, alpha_energy_MeV=4.0, dead_layer_um=0.2)
    assert seen == {"alpha_energy_MeV": 4.0, "dead_layer_um": 0.2}


def test_metadata_give_the_energy_left_in_the_epi():
    cfg = DeviceConfig()
    md = etna.run_cce(cfg, **BIAS, alpha_energy_MeV=3.0, dead_layer_um=0.5).metadata
    front = (0.5 + cfg.substrate_thickness_um) * 1e-4  # the p+ is crossed too
    assert md["alpha_energy_MeV"] == 3.0 and md["dead_layer_um"] == 0.5
    # a 3 MeV alpha (range < epi) stops in the epi
    assert md["epi_energy_MeV"] == pytest.approx(
        residual_energy_MeV("alpha", "sic", 3.0, front), rel=1e-12
    )


@pytest.mark.parametrize(
    "source, match",
    [
        (dict(dead_layer_um=0.5), "alpha_energy_MeV"),
        (dict(alpha_energy_MeV=0.0), "NIST table"),
        (dict(alpha_energy_MeV=float("nan")), "NIST table"),
        (dict(alpha_energy_MeV=5.0, dead_layer_um=-0.1), "dead_layer_um"),
        (dict(alpha_energy_MeV=5.0, dead_layer_um=float("nan")), "dead_layer_um"),
        (dict(alpha_energy_MeV=1.0, dead_layer_um=10.0), "reach the epi"),
    ],
)
def test_bad_source_is_refused(source, match):
    with pytest.raises(ValueError, match=match):
        etna.run_cce(DeviceConfig(), **BIAS, **source)


def test_compare_cce_uses_and_states_the_source():
    cfg = DeviceConfig()
    src = dict(alpha_energy_MeV=4.7576, dead_layer_um=0.5)
    r = etna.run_cce(cfg, **BIAS, **src)
    text = "V_V,CCE_fraction\n" + "".join(f"{v},{c}\n" for v, c in zip(r.x, r.y))
    data = M.load_cce_csv(text)
    cmp = M.compare_cce(data, cfg, **src)
    assert cmp.rms_cce < 1e-9
    assert "4.7576 MeV" in cmp.limits[0] and "0.5 um" in cmp.limits[0]
    assert not any("dead layers are not modelled" in x for x in cmp.limits)
    model = cmp.to_dict()["model"]
    assert model["alpha_energy_MeV"] == 4.7576 and model["dead_layer_um"] == 0.5

    default = M.compare_cce(data, dataclasses.replace(cfg))
    assert default.limits == CCE_LIMITS and default.limits[0] == CCE_SOURCE
    assert "alpha_energy_MeV" not in default.to_dict()["model"]
