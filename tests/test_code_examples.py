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


def test_ch11_cloud_platforms_examples():
    from datetime import datetime, timezone

    mod = _load_module(
        "code/ch11_cloud_platforms_examples.py",
        "ch11_cloud_platforms_examples",
    )
    parsed = mod.parse_goes_abi_filename(
        "ABI-L1b-RadF/2026/001/00/OR_ABI-L1b-RadF-M6C01_G19_s20260010000226_e20260010009534_c20260010009582.nc"
    )
    assert parsed["spacecraft"] == "G19"
    assert parsed["satellite_number"] == 19
    assert parsed["scan_mode"] == 6
    assert parsed["channel"] == 1
    assert abs(parsed["scan_duration_s"] - 570.8) < 1e-6
    assert abs(parsed["processing_latency_s"] - 4.8) < 1e-6

    p = mod.build_nodd_goes_prefix(19, "ABI-L2-MCMIPF", datetime(2026, 1, 1, 0, 0, tzinfo=timezone.utc))
    assert p["aws_s3_uri"] == "s3://noaa-goes19/ABI-L2-MCMIPF/2026/001/00/"
    assert p["gcs_uri"] == "gs://gcp-public-data-goes-19/ABI-L2-MCMIPF/2026/001/00/"
    assert "--no-sign-request" in p["aws_cli_command"]
    assert "UNSIGNED" in p["boto3_unsigned_hint"]

    h = mod.build_himawari_s3_prefix(9, datetime(2026, 1, 1, 0, 17, tzinfo=timezone.utc))
    assert h["aws_s3_uri"] == "s3://noaa-himawari9/AHI-L1b-FLDK/2026/01/01/0010/"

    c = mod.compute_egress_vs_colocated_cost(100.0, 12, n_external_users=10)
    assert abs(c["storage_cost_usd"] - 27600.0) < 1e-6
    assert abs(c["download_egress_cost_usd"] - 90000.0) < 1e-6
    assert 3.06 < c["breakeven_downloads_vs_storage"] < 3.07

    r_nc = mod.estimate_http_range_amplification(266.0, 256.0, 0.05, format_type="netcdf4_classic")
    r_kc = mod.estimate_http_range_amplification(266.0, 256.0, 0.05, format_type="kerchunk")
    r_zr = mod.estimate_http_range_amplification(266.0, 256.0, 0.05, format_type="zarr_v3_sharded")
    assert r_nc["estimated_latency_ms"] > r_kc["estimated_latency_ms"] > r_zr["estimated_latency_ms"]

    sg = mod.synthetic_green_reflectance(0.18, 0.14, 0.42)
    assert abs(sg["green_linear"] - 0.186) < 1e-12

    fire = mod.fire_hotspot_btd_detector(345.0, 298.0)
    cool = mod.fire_hotspot_btd_detector(295.0, 293.0)
    assert abs(fire["btd_k"] - 47.0) < 1e-9 and fire["is_fire"] is True
    assert cool["is_fire"] is False

    fixed, swapped = mod.normalize_stac_bbox([-5433892.69, 5433892.69, 5433893.21, -5433893.21])
    assert swapped is True
    assert fixed == [-5433892.69, -5433893.21, 5433893.21, 5433892.69]

    cat = mod.get_cloud_platform_catalog()
    assert len(cat) == 10
    assert sum(1 for item in cat if item["has_goes19"]) == 4
    assert (ROOT / "code" / "gee" / "goes_abi_truecolor_fire.js").exists()


def test_ch12_satpy_and_truecolor_rgb():
    import numpy as np

    mod = _load_module(
        "code/ch12_satpy_and_truecolor_rgb.py",
        "ch12_satpy_and_truecolor_rgb",
    )
    assert len(mod.FLEET_TRUECOLOR_BANDS) == 8
    assert mod.FLEET_TRUECOLOR_BANDS["GOES-R ABI (GOES-18/19)"]["sweep_axis"] == "x"
    non_goes = [v["sweep_axis"] for k, v in mod.FLEET_TRUECOLOR_BANDS.items() if "GOES-R" not in k]
    assert all(ax == "y" for ax in non_goes)

    assert 0.18 < mod.rayleigh_optical_depth(0.47) < 0.19
    assert 0.015 < mod.rayleigh_optical_depth(0.86) < 0.017
    assert float(mod.rayleigh_reflectance_single_scatter(0.47, 92.0, 30.0)) == 0.0
    assert 0.06 < float(mod.rayleigh_reflectance_single_scatter(0.47, 35.0, 42.0, 60.0)) < 0.075

    scene = mod.generate_synthetic_scene(height=32, width=32)
    out = mod.build_truecolor_pipeline(
        scene["red"],
        scene["blue"],
        scene["nir"],
        scene["ir103_bt_k"],
        scene["sza_deg"],
        scene["vza_deg"],
    )
    assert out["green_mode"] == "synthetic_bah2018"
    assert out["rgb_daynight_uint8"].shape == (32, 32, 3)
    assert out["rgb_daynight_uint8"].dtype == np.uint8

    # Verify NaN/Inf safety in uint8 scaler
    u = mod.scale_rgb_to_uint8(np.array([np.nan, np.inf, -np.inf, 0.5], dtype=np.float32))
    assert u.dtype == np.uint8 and int(u[3]) in (127, 128)
    assert "abi_l1b" in mod.satpy_multifleet_snippet("abi_l1b")


def test_ch13_algorithms_rgb_amv_fire():
    import numpy as np

    mod = _load_module(
        "code/ch13_algorithms_rgb_amv_fire.py",
        "ch13_algorithms_rgb_amv_fire",
    )
    # Planck round-trip
    rad = mod.planck_radiance_um(3.89, 950.0)
    assert abs(mod.inverse_planck_bt_k(3.89, rad) - 950.0) < 1e-8

    # Dozier sub-pixel fire unmixing & Wooster FRP
    l_mir, l_tir = mod.dozier_forward_radiance(950.0, 0.0020, 300.0)
    sol = mod.solve_dozier_subpixel_fire(l_mir, l_tir, 300.0, pixel_area_km2=4.0)
    assert sol["converged"] is True
    assert abs(sol["fire_temp_k"] - 950.0) < 1e-3
    assert abs(sol["fire_fraction"] - 0.0020) < 1e-5
    l_mir_bg, _ = mod.dozier_forward_radiance(300.0, 0.0, 300.0)
    frp_w = mod.compute_wooster_frp_mw(l_mir, l_mir_bg, pixel_area_km2=4.0)
    assert 390.0 < frp_w < 430.0

    # FFT normalized cross-correlation AMV tracking
    f0, f1 = mod.generate_synthetic_cloud_pair(true_dx_px=6.3, true_dy_px=-4.2, seed=42)
    amv = mod.track_amv_fft_ncc(f0, f1, template_size=32, max_lag_px=16)
    assert abs(amv["dx_px"] - 6.3) < 0.5
    assert abs(amv["dy_px"] - (-4.2)) < 0.5
    assert amv["peak_ncc"] > 0.9

    # Dust RGB, ash reverse absorption, and synthetic green
    rgb = mod.compute_eumetsat_dust_rgb(289.0, 290.0, 292.0)
    assert rgb.shape == (3,) and np.all((rgb >= 0.0) & (rgb <= 1.0))
    ash = mod.compute_ash_reverse_absorption_btd(240.0, 243.0)
    assert ash["btd_108_120_k"] == -3.0 and ash["ash_flag"] is True
    assert abs(mod.compute_bah_synthetic_green(0.12, 0.10, 0.45) - 0.144) < 1e-9

    # Double-penalty demo: shifted storm cell -> low CSI, higher large-scale FSS
    obs = np.zeros((40, 40), dtype=float)
    fcst = np.zeros((40, 40), dtype=float)
    obs[15:21, 15:21] = 10.0
    fcst[15:21, 22:28] = 10.0
    cm = mod.compute_contingency_metrics(fcst, obs, threshold=1.0)
    assert cm["csi"] == 0.0
    assert mod.compute_fractions_skill_score(fcst, obs, threshold=1.0, neighborhood_px=17) > 0.5
    assert (ROOT / "figures" / "fig13_geo_algorithms_fire_amv.png").exists()


def test_ch14_constellation_trade_space():
    mod = _load_module(
        "code/ch14_constellation_trade_space.py",
        "ch14_constellation_trade_space",
    )
    assert 2.78 < mod.required_aperture_m(0.64e-6, 35786.0, 10.0) < 2.80
    assert 0.23 < mod.required_aperture_m(10.8e-6, 35786.0, 2000.0) < 0.25
    assert 7.10 < mod.required_aperture_m(mod.C_LIGHT_M_S / 183e9, 35786.0, 10000.0) < 7.20
    ap = mod.required_aperture_m(0.64e-6, 35786.0, 500.0)
    assert abs(mod.diffraction_gsd_m(0.64e-6, 35786.0, ap) - 500.0) < 1e-9

    assert 5930.0 < mod.circular_orbital_period_s(705.0) < 5940.0
    assert 180.0 < mod.leo_swath_width_km(705.0, 7.5) < 190.0
    assert 15.9 < mod.equatorial_revisit_hours(705.0, 185.0, 1, True, 0.073) / 24.0 < 16.2

    diff_db = mod.free_space_path_loss_db(35786.0, 8.2) - mod.free_space_path_loss_db(705.0, 8.2)
    assert 34.0 < diff_db < 34.2
    assert len(mod.get_eo_trade_space_catalog()) == 18
    assert len(mod.get_geo_spacecraft_class_catalog()) == 12
    assert (ROOT / "figures" / "fig14_orbit_resolution_cadence_trade.png").exists()


def test_appA_diy_link_budget_and_pointing():
    mod = _load_module(
        "code/appA_diy_link_budget_and_pointing.py",
        "appA_diy_link_budget_and_pointing",
    )
    mia = mod.geo_pointing_angles(25.7617, -80.1918, -75.2, obs_alt_m=2.0)
    assert mia["visible"] is True
    assert 168.0 < mia["azimuth_deg"] < 169.5
    assert 59.0 < mia["elevation_deg"] < 60.0
    assert -11.0 < mia["pol_skew_deg"] < -9.5
    assert 36500.0 < mia["slant_range_km"] < 36600.0

    sp = mod.geo_pointing_angles(-23.5505, -46.6333, -75.2, obs_alt_m=760.0)
    assert sp["visible"] is True and 305.5 < sp["azimuth_deg"] < 307.0

    hidden = mod.geo_pointing_angles(0.0, 105.0, -75.2)
    assert hidden["visible"] is False
    assert len(mod.compute_city_pointing_table()) == 12

    assert 41100.0 < mod.slant_range_from_elevation_km(5.0) < 41150.0
    assert 189.2 < mod.free_space_path_loss_db(41126.8, 1694.1) < 189.4
    assert 22.2 < mod.parabolic_dish_gain_dbi(1.0, 1694.1, 0.55) < 22.6
    assert mod.coax_attenuation_db(15.0, 1694.1, "LMR-400") < mod.coax_attenuation_db(15.0, 1694.1, "RG-58")

    good = mod.diy_link_budget(30.0, dish_diameter_m=1.0)
    bad = mod.diy_link_budget(30.0, dish_diameter_m=1.0, pre_lna_loss_db=12.31, post_lna_loss_db=0.5)
    assert good["margin_db"] > 1.5
    assert bad["margin_db"] < -10.0
    assert (ROOT / "figures" / "figA_diy_link_budget_elevation.png").exists()


def test_appB_orbital_catalog_analysis():
    mod = _load_module(
        "code/appB_orbital_catalog_analysis.py",
        "appB_orbital_catalog_analysis",
    )
    assert mod.encode_alpha5_norad(60133) == "60133"
    assert mod.encode_alpha5_norad(100530) == "A0530"
    assert mod.decode_alpha5_norad("A0530") == 100530
    assert mod.decode_alpha5_norad("Z9999") == 339999

    satcat = mod.load_satcat_catalog()
    assert satcat["total_records"] == 87
    records = satcat["records"]
    norads = [int(r["NORAD_CAT_ID"]) for r in records]
    assert len(norads) == len(set(norads))
    # Ensure CubeSat false positive NUSAT-24 is excluded
    assert 52178 not in norads

    tles = mod.parse_tle_records(satcat_records=records)
    assert len(tles) == 47
    by_id = {int(t["norad_cat_id"]): t for t in tles}
    assert by_id[60133]["orbital_regime"] == "Equatorial GEO"
    assert -75.6 < by_id[60133]["epoch_subsat_lon_deg"] < -74.8
    assert by_id[27509]["orbital_regime"] == "IADC Graveyard"
    assert by_id[47719]["orbital_regime"] == "Molniya HEO"

    summ = mod.summarize_catalog_by_family(records, tles)
    assert len(summ) == 8
    discrep = mod.detect_status_orbit_discrepancies(records, tles)
    assert len(discrep) >= 5
    assert (ROOT / "figures" / "figB_geo_constellation_timeline_and_slots.png").exists()
