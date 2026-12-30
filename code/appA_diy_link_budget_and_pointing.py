#!/usr/bin/env python3
"""Reproducible DIY geostationary weather satellite link budget and antenna pointing models.

Generates:
  - figures/figA_diy_link_budget_elevation.png

All calculations execute completely offline using numpy and matplotlib and use
WGS-84 geodesy, SI constants, Friis transmission & cascaded noise-figure theory,
and published operational RF baselines (NOAA GOES-R HRIT/EMWIN & GRB, KMA GK-2A
LRIT, Roshydromet Elektro-L HRIT, EUMETCast Hot Bird 13G, JMA HimawariCast).
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Fundamental SI & WGS-84 Geodetic Constants
# ---------------------------------------------------------------------------
C_LIGHT_M_S = 299_792_458.0
K_BOLTZMANN_J_K = 1.380649e-23
K_BOLTZMANN_DBW_HZ_K = 10.0 * math.log10(K_BOLTZMANN_J_K)  # -228.599 dBW/(Hz K)
T0_REF_K = 290.0

WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
R_GEO_KM = 42164.1696  # Geostationary orbital radius from Earth's center (km)

# Representative coaxial cable attenuation models at 25 deg C (dB per 100 ft)
# Times Microwave LMR formulas: atten = k1 * sqrt(f_MHz) + k2 * f_MHz
COAX_CATALOG: dict[str, dict[str, float | str]] = {
    "LMR-400": {
        "impedance_ohm": 50.0,
        "k1_db_100ft": 0.122290,
        "k2_db_100ft": 0.000260,
        "notes": "Low-loss 50-ohm braided/foil coax (~18.0 dB / 100 m at 1694 MHz)",
    },
    "LMR-240": {
        "impedance_ohm": 50.0,
        "k1_db_100ft": 0.242080,
        "k2_db_100ft": 0.000330,
        "notes": "Flexible mid-loss 50-ohm coax (~34.5 dB / 100 m at 1694 MHz)",
    },
    "RG-6": {
        "impedance_ohm": 75.0,
        "k1_db_100ft": 0.195000,
        "k2_db_100ft": 0.000460,
        "notes": "75-ohm quad-shield TV/sat coax (~28.9 dB / 100 m at 1694 MHz; ~0.18 dB mismatch on 50-ohm ports)",
    },
    "RG-58": {
        "impedance_ohm": 50.0,
        "k1_db_100ft": 0.540000,
        "k2_db_100ft": 0.001650,
        "notes": "Thin high-loss 50-ohm coax (~82.1 dB / 100 m at 1694 MHz; avoid for L-band runs >2 m)",
    },
}

# Representative global L-band direct-broadcast targets for aperture trade studies
# Anchor date: December 30, 2026
L_BAND_TARGETS: list[dict[str, float | str]] = [
    {
        "name": "GK-2A LRIT (64 kbps BPSK)",
        "short_name": "GK-2A LRIT",
        "freq_mhz": 1692.14,
        "sat_eirp_dbw": 25.0,
        "bit_rate_bps": 64_000.0,
        "required_eb_n0_db": 4.6,
        "implementation_loss_db": 1.0,
        "color": "#009E73",
        "linestyle": "-",
    },
    {
        "name": "GOES-19/18 HRIT/EMWIN (400 kbps BPSK)",
        "short_name": "GOES HRIT/EMWIN",
        "freq_mhz": 1694.1,
        "sat_eirp_dbw": 25.0,
        "bit_rate_bps": 400_000.0,
        "required_eb_n0_db": 4.6,
        "implementation_loss_db": 1.0,
        "color": "#0072B2",
        "linestyle": "-",
    },
    {
        "name": "Elektro-L HRIT (665.4 kbps BPSK/QPSK)",
        "short_name": "Elektro-L HRIT",
        "freq_mhz": 1691.0,
        "sat_eirp_dbw": 24.5,
        "bit_rate_bps": 665_400.0,
        "required_eb_n0_db": 4.8,
        "implementation_loss_db": 1.0,
        "color": "#E69F00",
        "linestyle": "--",
    },
    {
        "name": "GOES-19/18 GRB (15.5 Mbps/pol DVB-S2)",
        "short_name": "GOES GRB (per pol)",
        "freq_mhz": 1686.6,
        "sat_eirp_dbw": 25.0,
        "bit_rate_bps": 15_500_000.0,
        "required_eb_n0_db": 3.90,  # QPSK 9/10 QEF Es/N0 = 6.42 dB -> Eb/N0 = 3.90 dB
        "implementation_loss_db": 1.0,
        "color": "#D55E00",
        "linestyle": "-.",
    },
]

# Representative global stations for the worked antenna pointing table
CITY_POINTING_BENCHMARKS: list[dict[str, float | str]] = [
    {"city": "Miami, FL, USA", "lat_deg": 25.7617, "lon_deg": -80.1918, "alt_m": 2.0,
     "satellite": "GOES-19 (East)", "sat_lon_deg": -75.2, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "Denver, CO, USA", "lat_deg": 39.7392, "lon_deg": -104.9903, "alt_m": 1609.0,
     "satellite": "GOES-19 (East)", "sat_lon_deg": -75.2, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "Seattle, WA, USA", "lat_deg": 47.6062, "lon_deg": -122.3321, "alt_m": 56.0,
     "satellite": "GOES-18 (West)", "sat_lon_deg": -137.0, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "Fairbanks, AK, USA", "lat_deg": 64.8378, "lon_deg": -147.7164, "alt_m": 136.0,
     "satellite": "GOES-18 (West)", "sat_lon_deg": -137.0, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "Honolulu, HI, USA", "lat_deg": 21.3069, "lon_deg": -157.8583, "alt_m": 6.0,
     "satellite": "GOES-18 (West)", "sat_lon_deg": -137.0, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "São Paulo, Brazil", "lat_deg": -23.5505, "lon_deg": -46.6333, "alt_m": 760.0,
     "satellite": "GOES-19 (East)", "sat_lon_deg": -75.2, "service": "HRIT/EMWIN (1694.1 MHz, Lin-V)"},
    {"city": "Seoul, South Korea", "lat_deg": 37.5665, "lon_deg": 126.9780, "alt_m": 38.0,
     "satellite": "GK-2A", "sat_lon_deg": 128.2, "service": "LRIT (1692.14 MHz, Lin-EW)"},
    {"city": "Sydney, Australia", "lat_deg": -33.8688, "lon_deg": 151.2093, "alt_m": 19.0,
     "satellite": "GK-2A", "sat_lon_deg": 128.2, "service": "LRIT (1692.14 MHz, Lin-EW)"},
    {"city": "Darmstadt, Germany", "lat_deg": 49.8728, "lon_deg": 8.6512, "alt_m": 144.0,
     "satellite": "Hot Bird 13G", "sat_lon_deg": 13.0, "service": "EUMETCast Europe (Ku, Lin-H/V)"},
    {"city": "London, UK", "lat_deg": 51.5074, "lon_deg": -0.1278, "alt_m": 11.0,
     "satellite": "Elektro-L No. 2", "sat_lon_deg": -14.5, "service": "HRIT/LRIT (1691.0 MHz, RHCP)"},
    {"city": "Bengaluru, India", "lat_deg": 12.9716, "lon_deg": 77.5946, "alt_m": 920.0,
     "satellite": "Elektro-L No. 3", "sat_lon_deg": 76.0, "service": "HRIT/LRIT (1691.0 MHz, RHCP)"},
    {"city": "Tokyo, Japan", "lat_deg": 35.6762, "lon_deg": 139.6503, "alt_m": 40.0,
     "satellite": "JCSAT-2B", "sat_lon_deg": 154.0, "service": "HimawariCast (4148 MHz, Lin-H)"},
]


# ---------------------------------------------------------------------------
# 1. Exact WGS-84 & Spherical GEO Antenna Pointing Geometry
# ---------------------------------------------------------------------------
def geo_pointing_angles(
    obs_lat_deg: float,
    obs_lon_deg: float,
    sat_lon_deg: float,
    obs_alt_m: float = 0.0,
    use_ellipsoid: bool = True,
) -> dict[str, float | bool]:
    """Compute true azimuth, elevation, slant range, and linear polarization skew.

    Sign convention for ``pol_skew_deg``:
      Angle (degrees) by which the satellite's equatorial-plane-normal (North-South
      linear vertical) electric-field vector is rotated **clockwise** when standing
      behind the dish looking toward the satellite.
      - Positive (+): rotate feed clockwise (looking toward satellite).
      - Negative (-): rotate feed counterclockwise (looking toward satellite).
      - At the satellite's meridian (obs_lon == sat_lon), pol_skew_deg == 0.0 deg.
      - Note: Circularly polarized links (RHCP/LHCP, e.g., Elektro-L, GOES GRB)
        are invariant to feed rotation (skew does not apply).
    """
    if not (-90.0 <= obs_lat_deg <= 90.0):
        raise ValueError("obs_lat_deg must lie in [-90, 90]")

    lat = math.radians(obs_lat_deg)
    lon = math.radians(obs_lon_deg)
    sat_lon = math.radians(sat_lon_deg)
    alt_km = obs_alt_m / 1000.0

    sin_lat, cos_lat = math.sin(lat), math.cos(lat)
    sin_lon, cos_lon = math.sin(lon), math.cos(lon)

    if use_ellipsoid:
        n_km = WGS84_A_KM / math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
        x_o = (n_km + alt_km) * cos_lat * cos_lon
        y_o = (n_km + alt_km) * cos_lat * sin_lon
        z_o = (n_km * (1.0 - WGS84_E2) + alt_km) * sin_lat
    else:
        r_o = WGS84_A_KM + alt_km
        x_o = r_o * cos_lat * cos_lon
        y_o = r_o * cos_lat * sin_lon
        z_o = r_o * sin_lat

    x_s = R_GEO_KM * math.cos(sat_lon)
    y_s = R_GEO_KM * math.sin(sat_lon)
    z_s = 0.0

    dx = x_s - x_o
    dy = y_s - y_o
    dz = z_s - z_o
    slant_km = math.sqrt(dx * dx + dy * dy + dz * dz)

    # Local East-North-Up (ENU) unit basis vectors in ECEF
    e_vec = (-sin_lon, cos_lon, 0.0)
    n_vec = (-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat)
    u_vec = (cos_lat * cos_lon, cos_lat * sin_lon, sin_lat)

    east = dx * e_vec[0] + dy * e_vec[1] + dz * e_vec[2]
    north = dx * n_vec[0] + dy * n_vec[1] + dz * n_vec[2]
    up = dx * u_vec[0] + dy * u_vec[1] + dz * u_vec[2]

    horiz = math.hypot(east, north)
    az_deg = math.degrees(math.atan2(east, north)) % 360.0
    el_deg = math.degrees(math.atan2(up, horiz))

    # Exact 3-D polarization skew in wavefront plane perpendicular to ray u_ray
    # Standing behind dish looking along u_ray toward satellite:
    #   local "right" = normalize(u_ray x u_vec)
    #   local "up"    = local_right x u_ray   (Wait: (u_ray x u_vec) x u_ray = u_vec - (u_vec.u_ray)u_ray!)
    u_ray = np.array([dx / slant_km, dy / slant_km, dz / slant_km], dtype=float)
    up_loc = np.array(u_vec, dtype=float)
    z_axis = np.array([0.0, 0.0, 1.0], dtype=float)

    right_wf = np.cross(u_ray, up_loc)
    right_norm = float(np.linalg.norm(right_wf))
    if right_norm < 1e-12:
        # Sub-satellite point directly overhead: polarization aligns with geographic N-S
        pol_skew_deg = 0.0
    else:
        right_wf /= right_norm
        up_wf = np.cross(right_wf, u_ray)
        up_wf /= float(np.linalg.norm(up_wf))

        # Satellite linear-vertical polarization vector (Earth spin axis projected onto wavefront plane)
        p_sat = z_axis - float(np.dot(z_axis, u_ray)) * u_ray
        p_norm = float(np.linalg.norm(p_sat))
        if p_norm < 1e-12:
            pol_skew_deg = 0.0
        else:
            p_sat /= p_norm
            # Ensure reference direction corresponds to "upward" half-plane (180 deg symmetry of linear pol)
            comp_right = float(np.dot(p_sat, right_wf))
            comp_up = float(np.dot(p_sat, up_wf))
            if comp_up < 0.0:
                comp_right = -comp_right
                comp_up = -comp_up
            # Clockwise angle from local "up" toward local "right" when looking toward satellite
            pol_skew_deg = math.degrees(math.atan2(comp_right, comp_up))

    return {
        "azimuth_deg": float(az_deg),
        "elevation_deg": float(el_deg),
        "slant_range_km": float(slant_km),
        "pol_skew_deg": float(pol_skew_deg),
        "visible": bool(el_deg > 0.0),
    }


def compute_city_pointing_table() -> list[dict[str, float | str | bool]]:
    """Compute worked pointing parameters for all global benchmark cities."""
    rows: list[dict[str, float | str | bool]] = []
    for item in CITY_POINTING_BENCHMARKS:
        pt = geo_pointing_angles(
            float(item["lat_deg"]),
            float(item["lon_deg"]),
            float(item["sat_lon_deg"]),
            obs_alt_m=float(item["alt_m"]),
            use_ellipsoid=True,
        )
        rows.append({**item, **pt})
    return rows


# ---------------------------------------------------------------------------
# 2. RF Propagation, Dish Gain, Coax Attenuation & Friis Cascaded Noise
# ---------------------------------------------------------------------------
def slant_range_from_elevation_km(
    elevation_deg: np.ndarray | float,
    r_earth_km: float = WGS84_A_KM,
    r_geo_km: float = R_GEO_KM,
) -> np.ndarray | float:
    """Compute GEO slant range (km) from local elevation angle (deg)."""
    el_rad = np.radians(np.asarray(elevation_deg, dtype=float))
    d = np.sqrt(r_geo_km ** 2 - (r_earth_km * np.cos(el_rad)) ** 2) - r_earth_km * np.sin(el_rad)
    if np.ndim(elevation_deg) == 0:
        return float(d)
    return d


def free_space_path_loss_db(
    slant_range_km: np.ndarray | float,
    freq_mhz: float,
) -> np.ndarray | float:
    """Compute Free-Space Path Loss FSPL (dB) = 20 log10(4 * pi * d * f / c)."""
    if freq_mhz <= 0.0:
        raise ValueError("freq_mhz must be positive")
    d_m = np.asarray(slant_range_km, dtype=float) * 1000.0
    if np.any(d_m <= 0.0):
        raise ValueError("slant_range_km must be positive")
    f_hz = freq_mhz * 1e6
    fspl = 20.0 * np.log10(4.0 * math.pi * d_m * f_hz / C_LIGHT_M_S)
    if np.ndim(slant_range_km) == 0:
        return float(fspl)
    return fspl


def parabolic_dish_gain_dbi(
    diameter_m: np.ndarray | float,
    freq_mhz: float,
    aperture_efficiency: float = 0.55,
) -> np.ndarray | float:
    """Compute parabolic dish peak gain (dBi) = 10 log10(eta * (pi * D / lambda)^2)."""
    if freq_mhz <= 0.0 or not (0.0 < aperture_efficiency <= 1.0):
        raise ValueError("freq_mhz must be positive and aperture_efficiency in (0, 1]")
    d = np.asarray(diameter_m, dtype=float)
    if np.any(d <= 0.0):
        raise ValueError("diameter_m must be positive")
    lam_m = C_LIGHT_M_S / (freq_mhz * 1e6)
    g_lin = aperture_efficiency * np.square(math.pi * d / lam_m)
    g_dbi = 10.0 * np.log10(g_lin)
    if np.ndim(diameter_m) == 0:
        return float(g_dbi)
    return g_dbi


def parabolic_beamwidth_deg(
    diameter_m: np.ndarray | float,
    freq_mhz: float,
    beam_factor_deg: float = 70.0,
) -> np.ndarray | float:
    """Compute approximate half-power (-3 dB) beamwidth theta_3dB ~= 70 * lambda / D (deg)."""
    if freq_mhz <= 0.0:
        raise ValueError("freq_mhz must be positive")
    d = np.asarray(diameter_m, dtype=float)
    if np.any(d <= 0.0):
        raise ValueError("diameter_m must be positive")
    lam_m = C_LIGHT_M_S / (freq_mhz * 1e6)
    bw = beam_factor_deg * lam_m / d
    if np.ndim(diameter_m) == 0:
        return float(bw)
    return bw


def coax_attenuation_db(
    length_m: float,
    freq_mhz: float,
    cable_type: str = "LMR-400",
) -> float:
    """Compute nominal coaxial cable attenuation (dB) at 25 deg C."""
    if length_m < 0.0 or freq_mhz <= 0.0:
        raise ValueError("length_m must be non-negative and freq_mhz positive")
    if cable_type not in COAX_CATALOG:
        raise ValueError(f"Unknown cable_type {cable_type!r}; choose from {sorted(COAX_CATALOG)}")
    spec = COAX_CATALOG[cable_type]
    db_per_100ft = float(spec["k1_db_100ft"]) * math.sqrt(freq_mhz) + float(spec["k2_db_100ft"]) * freq_mhz
    db_per_m = db_per_100ft / 30.48
    return float(db_per_m * length_m)


def noise_figure_to_temp_k(nf_db: float, t0_k: float = T0_REF_K) -> float:
    """Convert noise figure (dB) to equivalent noise temperature T_e = T0 * (10^(NF/10) - 1)."""
    if nf_db < 0.0:
        raise ValueError("nf_db must be non-negative")
    return float(t0_k * (10.0 ** (nf_db / 10.0) - 1.0))


def passive_loss_noise_temp_k(loss_db: float, t_phys_k: float = T0_REF_K) -> float:
    """Convert passive cable/connector insertion loss (dB) to equivalent noise temperature (K)."""
    if loss_db < 0.0:
        raise ValueError("loss_db must be non-negative")
    return float(t_phys_k * (10.0 ** (loss_db / 10.0) - 1.0))


def friis_cascaded_noise_temp_k(stages: list[tuple[float, float]]) -> float:
    """Compute cascaded receiver input noise temperature (K) via Friis's (1944) formula.

    Parameters
    ----------
    stages : list of (gain_db, noise_temp_k)
        Ordered RF chain stages from antenna port to demodulator. For a passive
        lossy cable/filter of loss L_dB > 0, pass gain_db = -L_dB and
        noise_temp_k = passive_loss_noise_temp_k(L_dB).
    """
    if not stages:
        raise ValueError("stages must be non-empty")
    t_total = 0.0
    cum_gain_lin = 1.0
    for gain_db, t_stage_k in stages:
        if t_stage_k < 0.0:
            raise ValueError("stage noise_temp_k must be non-negative")
        t_total += t_stage_k / cum_gain_lin
        cum_gain_lin *= 10.0 ** (gain_db / 10.0)
    return float(t_total)


def antenna_noise_temp_k(
    elevation_deg: np.ndarray | float,
    t_ground_k: float = 290.0,
    tau_zenith_np: float = 0.008,
    t_atm_mean_k: float = 275.0,
    t_cosmic_gal_k: float = 6.7,
) -> np.ndarray | float:
    """Model realistic L-band (1.7 GHz) DIY dish antenna noise temperature vs. elevation.

    Combines clear-sky atmospheric thermal emission + cosmic/galactic background
    with elevation-dependent ground spillover and grid-mesh leakage.
    """
    el = np.clip(np.asarray(elevation_deg, dtype=float), 1.0, 90.0)
    airmass = 1.0 / np.sin(np.radians(el))
    t_sky = t_cosmic_gal_k * np.exp(-tau_zenith_np * airmass) + t_atm_mean_k * (
        1.0 - np.exp(-tau_zenith_np * airmass)
    )
    # Feedhorn spillover + rear/mesh leakage increases smoothly at low elevation angles
    spillover_frac = 0.14 + 0.36 * np.exp(-el / 12.0)
    t_ant = (1.0 - spillover_frac) * t_sky + spillover_frac * t_ground_k
    if np.ndim(elevation_deg) == 0:
        return float(t_ant)
    return t_ant


# ---------------------------------------------------------------------------
# 3. Full End-to-End DIY Geostationary Link Budget
# ---------------------------------------------------------------------------
def diy_link_budget(
    elevation_deg: np.ndarray | float,
    dish_diameter_m: float = 1.0,
    freq_mhz: float = 1694.1,
    sat_eirp_dbw: float = 25.0,
    bit_rate_bps: float = 400_000.0,
    required_eb_n0_db: float = 4.6,
    aperture_efficiency: float = 0.55,
    lna_nf_db: float = 0.9,
    lna_gain_db: float = 38.0,
    pre_lna_loss_db: float = 0.5,
    post_lna_loss_db: float = 2.7,
    sdr_nf_db: float = 4.5,
    atm_and_misc_loss_db: float = 1.0,
    implementation_loss_db: float = 1.0,
) -> dict[str, np.ndarray | float]:
    """Evaluate complete DIY geostationary downlink budget vs. elevation angle.

    Default parameters represent GOES-19/18 HRIT/EMWIN (1694.1 MHz, 400 kbps BPSK)
    received on a 1.0 m grid/parabolic dish with feedhorn-mounted Nooelec
    SAWbird+ GOES LNA/SAW filter (NF ~ 0.9 dB, G ~ 38 dB), 0.5 dB jumper/feed
    loss before the LNA, 15 m LMR-400 coax (~2.7 dB) after the LNA, and an
    RTL-SDR Blog v4 (NF ~ 4.5 dB).
    """
    if bit_rate_bps <= 0.0:
        raise ValueError("bit_rate_bps must be positive")

    el = np.asarray(elevation_deg, dtype=float)
    d_km = slant_range_from_elevation_km(el)
    fspl = free_space_path_loss_db(d_km, freq_mhz)
    g_rx_dbi = float(parabolic_dish_gain_dbi(dish_diameter_m, freq_mhz, aperture_efficiency))
    bw_deg = float(parabolic_beamwidth_deg(dish_diameter_m, freq_mhz))

    t_ant = antenna_noise_temp_k(el)
    stages = [
        (-pre_lna_loss_db, passive_loss_noise_temp_k(pre_lna_loss_db)),
        (lna_gain_db, noise_figure_to_temp_k(lna_nf_db)),
        (-post_lna_loss_db, passive_loss_noise_temp_k(post_lna_loss_db)),
        (0.0, noise_figure_to_temp_k(sdr_nf_db)),
    ]
    t_rx_k = friis_cascaded_noise_temp_k(stages)
    t_sys_k = t_ant + t_rx_k

    g_over_t = g_rx_dbi - 10.0 * np.log10(t_sys_k)
    c_n0 = sat_eirp_dbw - fspl - atm_and_misc_loss_db + g_over_t - K_BOLTZMANN_DBW_HZ_K
    eb_n0 = c_n0 - 10.0 * math.log10(bit_rate_bps)
    threshold_eff = required_eb_n0_db + implementation_loss_db
    margin = eb_n0 - threshold_eff

    out: dict[str, np.ndarray | float] = {
        "slant_range_km": d_km,
        "fspl_db": fspl,
        "dish_gain_dbi": g_rx_dbi,
        "beamwidth_deg": bw_deg,
        "t_ant_k": t_ant,
        "t_rx_k": t_rx_k,
        "t_sys_k": t_sys_k,
        "g_over_t_db_k": g_over_t,
        "c_n0_db_hz": c_n0,
        "eb_n0_db": eb_n0,
        "effective_threshold_db": float(threshold_eff),
        "margin_db": margin,
    }
    if np.ndim(elevation_deg) == 0:
        return {k: float(v) for k, v in out.items()}
    return out


# ---------------------------------------------------------------------------
# 4. Publication Figure Generator
# ---------------------------------------------------------------------------
def generate_figure(output_path: Path) -> None:
    """Generate 4-panel publication figure figures/figA_diy_link_budget_elevation.png."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.0,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
        "legend.fontsize": 8.6,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    el_grid = np.linspace(5.0, 85.0, 321)
    dishes = [
        (0.8, "#D55E00", "--", "0.8 m dish (compact)"),
        (1.0, "#0072B2", "-", "1.0 m dish (standard DIY)"),
        (1.2, "#009E73", "-", "1.2 m dish (low-el recommended)"),
        (1.8, "#CC79A7", "-.", "1.8 m dish (high-margin)"),
    ]

    # Compare proper feed-mounted LNA vs. putting 15 m RG-58 BEFORE LNA (classic beginner error)
    rg58_15m_loss = coax_attenuation_db(15.0, 1694.1, "RG-58")
    bad_lna_budget = diy_link_budget(
        el_grid,
        dish_diameter_m=1.0,
        pre_lna_loss_db=rg58_15m_loss,
        post_lna_loss_db=0.5,
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.4), dpi=300)
    fig.suptitle(
        "DIY Geostationary Weather Satellite L-Band Link Budget & Aperture Trade Space (1694.1 MHz)",
        fontsize=13.0,
        fontweight="bold",
        y=0.985,
    )

    # --- Panel (a): G/T vs Elevation ---
    ax_a = axes[0, 0]
    for d_m, col, ls, lbl in dishes:
        res = diy_link_budget(el_grid, dish_diameter_m=d_m)
        ax_a.plot(el_grid, res["g_over_t_db_k"], color=col, linestyle=ls, linewidth=2.1, label=lbl)
    ax_a.axhline(1.0, color="#444444", linestyle=":", linewidth=1.4, label="NOAA HRIT LNA baseline (+1.0 dB/K)")
    ax_a.set_title("(a) Ground Station Figure of Merit ($G/T$) vs. Elevation")
    ax_a.set_xlabel("Satellite Elevation Angle (deg)")
    ax_a.set_ylabel("Figure of Merit, $G/T$ (dB/K)")
    ax_a.set_xlim(5, 85)
    ax_a.set_ylim(-4.2, 9.8)
    ax_a.grid(True, alpha=0.28, linestyle="--")
    ax_a.annotate(
        "Ground spillover raises\n$T_{\\mathrm{sys}}$ at low elevation",
        xy=(8.5, -0.7),
        xytext=(24.0, -3.5),
        fontsize=8.5,
        color="#333333",
        arrowprops={"arrowstyle": "->", "color": "#555555", "lw": 1.1},
    )
    ax_a.legend(loc="upper right", frameon=True, framealpha=0.95)

    # --- Panel (b): C/N0 vs Elevation (including LNA placement trap) ---
    ax_b = axes[0, 1]
    for d_m, col, ls, lbl in dishes:
        res = diy_link_budget(el_grid, dish_diameter_m=d_m)
        ax_b.plot(el_grid, res["c_n0_db_hz"], color=col, linestyle=ls, linewidth=2.1, label=lbl)
    ax_b.plot(
        el_grid,
        bad_lna_budget["c_n0_db_hz"],
        color="#882255",
        linestyle=":",
        linewidth=2.3,
        label=f"1.0 m + 15 m RG-58 before LNA ({rg58_15m_loss:.1f} dB)",
    )
    ax_b.axhline(
        10.0 * math.log10(400_000.0) + 5.6,
        color="#B22222",
        linestyle="--",
        linewidth=1.3,
        label="HRIT 400 kbps lock floor (61.6 dB-Hz)",
    )
    ax_b.set_title("(b) Carrier-to-Noise Density ($C/N_0$) & LNA Placement Penalty")
    ax_b.set_xlabel("Satellite Elevation Angle (deg)")
    ax_b.set_ylabel("Received $C/N_0$ (dB-Hz)")
    ax_b.set_xlim(5, 85)
    ax_b.set_ylim(45.5, 74.5)
    ax_b.grid(True, alpha=0.28, linestyle="--")
    ax_b.annotate(
        "Friis penalty (~15 dB loss):\nmount LNA at dish feed!",
        xy=(24.0, float(np.interp(24.0, el_grid, bad_lna_budget["c_n0_db_hz"]))),
        xytext=(10.0, 54.0),
        fontsize=8.5,
        color="#882255",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 1.2},
    )
    ax_b.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), frameon=True, framealpha=0.96, fontsize=7.8)

    # --- Panel (c): GOES-19 HRIT/EMWIN Eb/N0 Link Margin vs Elevation ---
    ax_c = axes[1, 0]
    ax_c.axhspan(-3.0, 0.0, color="#FADBD8", alpha=0.55, label="No Viterbi lock (margin < 0 dB)")
    ax_c.axhspan(0.0, 2.0, color="#FCF3CF", alpha=0.55, label="Marginal / weather-sensitive (0–2 dB)")
    ax_c.axhline(0.0, color="#B22222", linewidth=1.4)
    ax_c.axhline(2.0, color="#B7950B", linestyle=":", linewidth=1.2)

    for d_m, col, ls, lbl in dishes:
        res = diy_link_budget(el_grid, dish_diameter_m=d_m)
        ax_c.plot(el_grid, res["margin_db"], color=col, linestyle=ls, linewidth=2.1, label=lbl)

    # Annotate widely spaced real city elevations on the 1.0 m curve
    city_markers = [
        ("Fairbanks\n(GOES-18)", geo_pointing_angles(64.8378, -147.7164, -137.0, 136.0)["elevation_deg"], (0, -42)),
        ("Denver\n(GOES-19)", geo_pointing_angles(39.7392, -104.9903, -75.2, 1609.0)["elevation_deg"], (0, -54)),
        ("Miami\n(GOES-19)", geo_pointing_angles(25.7617, -80.1918, -75.2, 2.0)["elevation_deg"], (0, -64)),
    ]
    res_1m = diy_link_budget(el_grid, dish_diameter_m=1.0)
    for cname, cel, offset in city_markers:
        cmarg = float(np.interp(cel, el_grid, res_1m["margin_db"]))
        ax_c.scatter([cel], [cmarg], color="#0072B2", edgecolor="white", s=48, zorder=6)
        ax_c.annotate(
            f"{cname}\n({cel:.0f}°)",
            xy=(cel, cmarg),
            xytext=offset,
            textcoords="offset points",
            fontsize=8.0,
            color="#0B3C5D",
            ha="center",
            va="top",
            bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "none", "alpha": 0.72},
            arrowprops={"arrowstyle": "->", "color": "#0B3C5D", "lw": 0.9},
        )

    ax_c.set_title("(c) GOES-19/18 HRIT/EMWIN $E_b/N_0$ Link Margin (400 kbps)")
    ax_c.set_xlabel("Satellite Elevation Angle (deg)")
    ax_c.set_ylabel("Demodulator Link Margin (dB)")
    ax_c.set_xlim(5, 85)
    ax_c.set_ylim(-2.8, 10.6)
    ax_c.grid(True, alpha=0.28, linestyle="--")
    ax_c.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.95, fontsize=7.6)

    # --- Panel (d): Dish Diameter vs Margin Across Target L-Band Services (30 deg El) ---
    ax_d = axes[1, 1]
    d_grid = np.linspace(0.6, 4.6, 201)
    ax_d.axhspan(-17.5, 0.0, color="#FADBD8", alpha=0.45)
    ax_d.axhline(0.0, color="#B22222", linewidth=1.4, label="Lock threshold (0 dB margin)")
    ax_d.axvspan(0.95, 1.25, color="#D6EAF8", alpha=0.55, label="Typical DIY grid dish (1.0–1.2 m)")
    ax_d.axvspan(3.8, 4.5, color="#FDEBD0", alpha=0.65, label="Operational GRB dish (3.8–4.5 m)")

    for svc in L_BAND_TARGETS:
        # Evaluate dish sweep at representative 30 deg mid-latitude elevation
        # For GRB, professional dish uses low-noise LNA (~85 K T_sys total -> pre_lna 0.2 dB, LNA NF 0.55 dB)
        if "GRB" in str(svc["short_name"]):
            margins = [
                diy_link_budget(
                    30.0,
                    dish_diameter_m=float(dm),
                    freq_mhz=float(svc["freq_mhz"]),
                    sat_eirp_dbw=float(svc["sat_eirp_dbw"]),
                    bit_rate_bps=float(svc["bit_rate_bps"]),
                    required_eb_n0_db=float(svc["required_eb_n0_db"]),
                    aperture_efficiency=0.62,
                    lna_nf_db=0.55,
                    pre_lna_loss_db=0.2,
                    post_lna_loss_db=1.5,
                    implementation_loss_db=float(svc["implementation_loss_db"]),
                )["margin_db"]
                for dm in d_grid
            ]
        else:
            margins = [
                diy_link_budget(
                    30.0,
                    dish_diameter_m=float(dm),
                    freq_mhz=float(svc["freq_mhz"]),
                    sat_eirp_dbw=float(svc["sat_eirp_dbw"]),
                    bit_rate_bps=float(svc["bit_rate_bps"]),
                    required_eb_n0_db=float(svc["required_eb_n0_db"]),
                    implementation_loss_db=float(svc["implementation_loss_db"]),
                )["margin_db"]
                for dm in d_grid
            ]
        ax_d.plot(
            d_grid,
            margins,
            color=str(svc["color"]),
            linestyle=str(svc["linestyle"]),
            linewidth=2.2,
            label=str(svc["name"]),
        )

    ax_d.set_title("(d) Required Dish Aperture Across L-Band Services (30° Elevation)")
    ax_d.set_xlabel("Parabolic Dish Diameter, $D$ (m)")
    ax_d.set_ylabel("Demodulator Link Margin (dB)")
    ax_d.set_xlim(0.6, 4.6)
    ax_d.set_ylim(-17.0, 23.0)
    ax_d.grid(True, alpha=0.28, linestyle="--")
    ax_d.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.6)

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.955))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute DIY GEO ground station pointing & link budget")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("figures/figA_diy_link_budget_elevation.png"),
        help="Path to write publication figure PNG",
    )
    args = parser.parse_args()

    print("=== Worked Global Antenna Pointing Table (WGS-84) ===")
    for r in compute_city_pointing_table():
        print(
            f"{r['city']:20s} -> {r['satellite']:16s} | "
            f"Az={r['azimuth_deg']:6.2f}°  El={r['elevation_deg']:5.2f}°  "
            f"Skew={r['pol_skew_deg']:+6.2f}°  Range={r['slant_range_km']:8.1f} km"
        )

    print("\n=== Coax Attenuation at 1694.1 MHz (15 m run) ===")
    for ctype in ("LMR-400", "RG-6", "LMR-240", "RG-58"):
        print(f"  {ctype:8s}: {coax_attenuation_db(15.0, 1694.1, ctype):5.2f} dB / 15 m  "
              f"({coax_attenuation_db(100.0, 1694.1, ctype):5.2f} dB / 100 m)")

    print("\n=== GOES-19 HRIT/EMWIN 1.0 m Dish Link Budget Summary (1694.1 MHz, 400 kbps) ===")
    for el in (5.0, 15.0, 30.0, 45.0, 60.0):
        b = diy_link_budget(el, dish_diameter_m=1.0)
        print(
            f"  El={el:4.1f}° | d={b['slant_range_km']:7.1f} km | FSPL={b['fspl_db']:6.2f} dB | "
            f"T_sys={b['t_sys_k']:5.1f} K | G/T={b['g_over_t_db_k']:+5.2f} dB/K | "
            f"C/N0={b['c_n0_db_hz']:5.2f} dB-Hz | Eb/N0={b['eb_n0_db']:5.2f} dB | "
            f"Margin={b['margin_db']:+5.2f} dB"
        )

    print("\n=== Friis LNA Placement Comparison (1.0 m Dish, 30 deg El, 15 m RG-58) ===")
    good = diy_link_budget(30.0, dish_diameter_m=1.0, pre_lna_loss_db=0.5, post_lna_loss_db=coax_attenuation_db(15.0, 1694.1, "LMR-400"))
    bad = diy_link_budget(30.0, dish_diameter_m=1.0, pre_lna_loss_db=coax_attenuation_db(15.0, 1694.1, "RG-58"), post_lna_loss_db=0.5)
    print(f"  LNA at feedhorn (LMR-400): T_rx={good['t_rx_k']:6.1f} K, T_sys={good['t_sys_k']:6.1f} K, Margin={good['margin_db']:+6.2f} dB")
    print(f"  15 m RG-58 BEFORE LNA    : T_rx={bad['t_rx_k']:6.1f} K, T_sys={bad['t_sys_k']:6.1f} K, Margin={bad['margin_db']:+6.2f} dB")

    generate_figure(args.output)
    print(f"\nWrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
