"""Offline smoke and unit tests for reproducible scripts, GCMD KMS index, and data files."""

from pathlib import Path
import importlib.util
import json
import py_compile
import sys

ROOT = Path(__file__).resolve().parent.parent


def _load_module(rel_path: str, name: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_python_scripts_compile():
    for folder in ("scripts", "code"):
        d = ROOT / folder
        if not d.exists():
            continue
        for py_file in sorted(d.rglob("*.py")):
            py_compile.compile(str(py_file), doraise=True)


def test_gcmd_kms_index_integrity():
    index_path = ROOT / "data" / "gcmd" / "index.json"
    assert index_path.exists(), "data/gcmd/index.json missing"
    data = json.loads(index_path.read_text(encoding="utf-8"))
    assert data.get("keyword_version")
    schemes = data.get("schemes", {})
    for required in ("sciencekeywords", "platforms", "instruments", "providers"):
        assert required in schemes and len(schemes[required]) > 100
    # Verify known Himawari-8 UUID
    assert "dd2591d9-35a1-4037-9664-bbfcf4c80b71" in schemes["platforms"]


def test_ch01_geo_orbits_and_radiative_transfer():
    import numpy as np

    mod = _load_module(
        "code/ch01_geo_orbits_and_radiative_transfer.py",
        "ch01_geo_orbits_and_radiative_transfer",
    )
    k = mod.geo_keplerian_constants()
    assert 86164.0 < k["T_sidereal_s"] < 86164.2
    assert 42164.0 < k["r_geo_km"] < 42164.3
    assert k["r_geo_j2_km"] > k["r_geo_km"] + 0.4
    assert 35785.8 < k["h_geo_km"] < 35786.3
    assert 3.074 < k["v_geo_km_s"] < 3.075
    assert 81.2 < k["horizon_angle_deg"] < 81.4
    assert 0.119 < k["nadir_light_time_s"] < 0.120

    eq = mod.geo_equilibrium_longitudes(include_higher_order=True)
    assert any(-105.5 < x < -104.5 for x in eq["stable_deg_e"])
    assert any(74.5 < x < 75.5 for x in eq["stable_deg_e"])
    assert any(-12.0 < x < -11.0 for x in eq["unstable_deg_e"])
    assert any(161.5 < x < 162.5 for x in eq["unstable_deg_e"])

    assert abs(float(mod.geo_longitudinal_acceleration(75.0))) < 1e-4
    assert float(mod.geo_annual_ew_delta_v(75.0)) < 0.05
    assert 1.9 < float(mod.geo_annual_ew_delta_v(120.0)) < 2.2

    days = np.arange(1, 366)
    ecl = mod.geo_eclipse_duration_minutes(days, mode="cylindrical")
    assert 68.5 < float(np.max(ecl)) < 70.5
    assert float(mod.geo_eclipse_duration_minutes(172)) == 0.0
    assert float(mod.geo_eclipse_duration_minutes(355)) == 0.0

    kourou = mod.gto_to_geo_delta_v(5.23)
    canav = mod.gto_to_geo_delta_v(28.49)
    baik = mod.gto_to_geo_delta_v(45.92)
    assert kourou["dv_total_km_s"] < canav["dv_total_km_s"] < baik["dv_total_km_s"]

    gy = mod.iadc_graveyard_altitude_km(c_r=1.3, area_to_mass_m2_kg=0.025)
    assert abs(gy["delta_h_min_km"] - 267.5) < 1e-6
    assert 10.5 < gy["dv_300km_m_s"] < 11.5

    rad = mod.planck_spectral_radiance(10.35, 300.0)
    assert 9.5 < rad < 10.2
    assert abs(mod.brightness_temperature(10.35, rad) - 300.0) < 1e-9
    assert 0.49 < mod.wien_peak_wavelength_um(5778.0) < 0.51
    assert 3.9 < mod.solar_thermal_crossover_um() < 4.3
    assert abs(mod.schwarzschild_toa_radiance(10.35, 300.0, 220.0, 0.0, 0.98) - 0.98 * rad) < 1e-9

    assert (ROOT / "figures" / "fig01_geo_eclipse_and_drift.png").exists()
    assert (ROOT / "figures" / "fig01_geo_spectral_windows.png").exists()
