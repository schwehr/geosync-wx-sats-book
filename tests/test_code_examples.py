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


def test_ch03_geo_power_propulsion_budget():
    mod = _load_module(
        "code/ch03_geo_power_propulsion_budget.py",
        "ch03_geo_power_propulsion_budget",
    )
    assert 4120.0 < mod.solar_array_power_curve(15.0, 5100.0, 0.014) < 4135.0
    assert abs(mod.solar_array_power_curve(0.0, 5100.0, 0.014) - 5100.0) < 1e-9
    assert 17.5 < mod.solar_array_area_m2(5100.0, cell_efficiency=0.295) < 18.5

    bat = mod.eclipse_battery_sizing(3800.0)
    assert 4520.0 < bat["delivered_energy_wh"] < 4535.0
    assert 6700.0 < bat["nameplate_energy_wh"] < 6720.0
    assert 95.0 < bat["capacity_ah"] < 96.5
    assert 53.0 < bat["battery_mass_kg"] < 54.5

    assert 0.435 < mod.tsiolkovsky_propellant_fraction(1836.0, 324.0) < 0.445
    bud = mod.geo_mission_delta_v_budget(15.0)
    assert abs(bud["dv_ns_sk_m_s"] - 712.5) < 1e-6
    assert 780.0 < bud["dv_on_orbit_m_s"] < 786.0
    assert 2615.0 < bud["dv_total_m_s"] < 2625.0

    hyb = mod.hybrid_propulsion_mass_fraction(15.0)
    assert 0.470 < hyb["total_prop_fraction"] < 0.476
    assert 0.440 < hyb["gto_prop_fraction"] < 0.446
    assert 0.028 < hyb["sk_prop_fraction"] < 0.033

    dm = mod.hybrid_propulsion_mass_fraction(
        15.0, isp_chem_s=324.0, isp_sk_s=225.0, sk_cosine_loss_factor=1.05
    )
    assert 0.610 < dm["total_prop_fraction"] < 0.617
    assert 0.273 < mod.all_electric_geo_propellant_fraction(15.0) < 0.280
    assert (ROOT / "figures" / "fig03_geo_stationkeeping_power.png").exists()


def test_ch05_global_bus_comparison():
    import math

    mod = _load_module("code/ch05_global_bus_comparison.py", "ch05_global_bus_comparison")
    geo = mod.get_global_geo_bus_dataset(include_heo=False)
    all_recs = mod.get_global_geo_bus_dataset(include_heo=True)
    assert len(geo) == 17 and len(all_recs) == 18
    assert len({r["fleet"] for r in geo}) == 7
    assert all(r["specific_power_w_kg"] > 0 for r in all_recs)

    assert 0.592 < mod.specific_power_w_per_kg(3200.0, 5400.0) < 0.593
    assert 0.217 < mod.specific_power_w_per_kg(300.0, 1380.0) < 0.218
    assert abs(mod.spin_vs_three_axis_power_ratio() - math.pi) < 1e-12
    assert 0.600 < mod.propellant_mass_fraction(2275.0, 907.0) < 0.603
    assert 2835.0 < mod.tsiolkovsky_delta_v_m_s(2275.0, 907.0, 315.0) < 2845.0

    summ = mod.summarize_by_stabilization()
    assert summ["spin"]["count"] == 4.0 and summ["3-axis"]["count"] == 13.0
    assert summ["3-axis"]["mean_eol_power_w"] > 5.0 * summ["spin"]["mean_eol_power_w"]
    fleets = mod.fleet_evolution_metrics()
    assert len(fleets) == 7
    assert (ROOT / "figures" / "fig05_global_geo_bus_comparison.png").exists()


def test_ch06_spectral_bands_and_calibration():
    mod = _load_module(
        "code/ch06_spectral_bands_and_calibration.py",
        "ch06_spectral_bands_and_calibration",
    )
    assert 2.75 < mod.diffraction_limit_urad(0.64, 0.28) < 2.82
    assert 53.4 < mod.diffraction_limit_urad(12.3, 0.28) < 53.8
    assert 0.098 < mod.diffraction_ground_footprint_km(0.64, 0.28) < 0.102
    assert 1.90 < mod.diffraction_ground_footprint_km(12.3, 0.28) < 1.94
    assert 0.93 < mod.diffraction_ground_footprint_km(10.8, 0.50) < 0.96

    limb = mod.igfov_and_gsd_km(55.888, 1.0, nadir_angle_deg=8.2)
    assert 70.0 < limb["view_zenith_deg"] < 71.0
    assert 3.60 < limb["area_stretch_factor"] < 3.75
    assert mod.diffraction_mtf(0.0) == 1.0 and mod.diffraction_mtf(1.0) == 0.0
    assert 0.38 < mod.diffraction_mtf(0.5) < 0.40

    assert 1.10 < mod.semiconductor_cutoff_wavelength_um(1.12) < 1.12
    assert 1.66 < mod.semiconductor_cutoff_wavelength_um(0.74) < 1.69
    assert 5.35 < mod.semiconductor_cutoff_wavelength_um(0.23) < 5.43
    assert 11.15 < mod.hgcdte_cutoff_um(0.220, 60.0) < 11.35

    rad = mod.planck_radiance_w_m2_sr_um(10.35, 300.0)
    assert abs(mod.brightness_temperature_k(10.35, rad) - 300.0) < 1e-9
    bud = mod.calibration_uncertainty_budget_k(10.35, 300.0)
    assert 0.090 < bud["rss_1sigma_k"] < 0.098
    assert 0.180 < bud["expanded_k2_k"] < 0.195

    summ = mod.summarize_imager_catalog()
    assert len(summ) == 8
    assert summ["ABI"]["has_green_051"] is False
    assert summ["AHI"]["has_green_051"] is True
    assert summ["AMI"]["has_green_051"] is True and summ["AMI"]["has_cirrus_138"] is True
    assert summ["FCI"]["min_ir_gsd_km"] == 1.0
    assert (ROOT / "figures" / "fig06_geo_imager_spectral_bands.png").exists()


def test_ch07_sounding_weighting_functions():
    import numpy as np

    mod = _load_module(
        "code/ch07_sounding_weighting_functions.py",
        "ch07_sounding_weighting_functions",
    )
    assert abs(mod.standard_atmosphere_altitude_km(1013.25)) < 1e-9
    assert 10.99 < mod.standard_atmosphere_altitude_km(226.3206) < 11.01
    assert 226.30 < mod.standard_atmosphere_pressure_hpa(11.0) < 226.35
    assert mod.clear_sky_transmittance(500.0, 4.0, 2.0, 60.0) < mod.clear_sky_transmittance(500.0, 4.0, 2.0, 0.0)

    p_grid = np.geomspace(10.0, 1013.25, 600)
    tau_520 = (1013.25 / 520.0) ** 2.0
    w_n = mod.weighting_function_lnp(p_grid, tau_520, 2.0, normalize=True)
    w_b = mod.band_averaged_weighting_function(p_grid, tau_520, 2.0, spectral_spread_dex=0.75, n_sub=51, normalize=True)
    fn = mod.weighting_function_fwhm_km(p_grid, w_n)
    fb = mod.weighting_function_fwhm_km(p_grid, w_b)
    assert 515.0 < fn["peak_pressure_hpa"] < 522.0
    assert fb["fwhm_km"] > fn["fwhm_km"]

    box = mod.fts_spectral_resolution_cm1(0.8, "boxcar")
    ham = mod.fts_spectral_resolution_cm1(0.8, "hamming")
    assert abs(box["sampling_cm1"] - 0.625) < 1e-12
    assert ham["fwhm_cm1"] > box["fwhm_cm1"]
    assert abs(mod.spectral_resolving_power(700.0, 0.625) - 1120.0) < 1e-9

    narrow = mod.lightning_snr_passband_gain(0.25, 0.05, 1.1)
    wide = mod.lightning_snr_passband_gain(0.25, 0.05, 100.0)
    assert 90.9 < narrow["signal_to_background_ratio"] / wide["signal_to_background_ratio"] < 91.0
    assert abs(mod.gsics_double_difference(250.35, 250.10, 249.80, 249.70) - 0.15) < 1e-9
    assert len(mod.SOUNDING_INSTRUMENT_CATALOG) == 9
    assert (ROOT / "figures" / "fig07_sounding_weighting_functions.png").exists()


def test_ch10_geo_projection_and_parallax():
    import numpy as np

    mod = _load_module(
        "code/ch10_geo_projection_and_parallax.py",
        "ch10_geo_projection_and_parallax",
    )
    assert len(mod.FLEET_PROJECTION_PARAMS) == 9

    # Geodetic <-> geocentric latitude round-trip
    for lat in (-60.0, -34.6, 0.0, 25.8, 45.0, 60.0):
        lat_c = mod.geodetic_to_geocentric_lat(lat)
        assert abs(mod.geocentric_to_geodetic_lat(lat_c) - lat) < 1e-12
    assert abs(mod.geodetic_to_geocentric_lat(0.0)) < 1e-12

    # ECEF round-trip
    x, y, z = mod.geodetic_to_ecef(39.74, -104.99, alt_m=1609.0)
    lat2, lon2, alt2 = mod.ecef_to_geodetic(x, y, z)
    assert abs(lat2 - 39.74) < 1e-9
    assert abs(lon2 - (-104.99)) < 1e-9
    assert abs(alt2 - 1609.0) < 1e-4

    # Forward <-> inverse round-trip for both sweep='x' and sweep='y'
    test_pts = [(0.0, -75.2), (25.76, -80.19), (39.74, -104.99), (47.61, -122.33), (-34.60, -58.38)]
    for sweep in ("x", "y"):
        for lat, lon in test_pts:
            xr, yr = mod.geo_forward(lat, lon, lon_0_deg=-75.2, sweep=sweep)
            rlat, rlon = mod.geo_inverse(xr, yr, lon_0_deg=-75.2, sweep=sweep)
            assert abs(rlat - lat) < 1e-6
            assert abs(rlon - lon) < 1e-6

    # CGMS col/row <-> radians round-trip
    c, r = mod.cgms_radians_to_col_row(0.02, -0.03, 1856.0, 1856.0, 13642337.0, 13642337.0)
    xr2, yr2 = mod.cgms_col_row_to_radians(c, r, 1856.0, 1856.0, 13642337.0, 13642337.0)
    assert abs(xr2 - 0.02) < 1e-12 and abs(yr2 - (-0.03)) < 1e-12

    # Off-Earth and beyond-horizon guards
    sx, sy = mod.geo_inverse(0.18, 0.18, lon_0_deg=-75.2, sweep="x")
    assert np.isnan(sx) and np.isnan(sy)
    ax, ay = mod.geo_forward(61.2, -149.9, lon_0_deg=-75.2, sweep="x")
    assert np.isnan(ax) and np.isnan(ay)

    # sweep='x' vs sweep='y' mismatch: 0 km at nadir, >25 km at Seattle
    nadir = mod.sweep_axis_mismatch_km(0.0, -75.2, lon_0_deg=-75.2)
    miami = mod.sweep_axis_mismatch_km(25.76, -80.19, lon_0_deg=-75.2)
    seattle = mod.sweep_axis_mismatch_km(47.61, -122.33, lon_0_deg=-75.2)
    assert nadir["error_km"] < 1e-6
    assert 1.3 < miami["error_km"] < 1.7
    assert 25.5 < seattle["error_km"] < 28.0

    # Viewing geometry & foreshortening
    vg_nadir = mod.viewing_geometry_and_footprint(0.0, -75.2, lon_0_deg=-75.2)
    vg_denver = mod.viewing_geometry_and_footprint(39.74, -104.99, lon_0_deg=-75.2)
    assert vg_nadir["visible"] is True and abs(vg_nadir["area_factor"] - 1.0) < 1e-4
    assert vg_denver["visible"] is True and vg_denver["area_factor"] > 1.5

    # Cloud-top parallax forward & exact inverse round-trip
    pf = mod.cloud_parallax_forward(25.76, -80.19, 15.0, lon_0_deg=-75.2)
    pc = mod.cloud_parallax_correct(pf["lat_app_deg"], pf["lon_app_deg"], 15.0, lon_0_deg=-75.2)
    assert 8.0 < pf["shift_km"] < 10.0
    assert abs(pc["lat_true_deg"] - 25.76) < 1e-6
    assert abs(pc["lon_true_deg"] - (-80.19)) < 1e-6

    assert (ROOT / "figures" / "fig10_geo_projection_and_foreshortening.png").exists()
    assert (ROOT / "figures" / "fig10_cloud_parallax_geometry.png").exists()
