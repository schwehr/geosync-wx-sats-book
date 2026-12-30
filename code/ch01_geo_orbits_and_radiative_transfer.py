#!/usr/bin/env python3
"""Reproducible orbital mechanics and radiative transfer calculations for Chapter 1.

Generates:
  - figures/fig01_geo_eclipse_and_drift.png
  - figures/fig01_geo_spectral_windows.png

All calculations use standard WGS 84 / IERS / EGM2008 / CODATA physical constants
and execute completely offline with numpy, scipy, and matplotlib.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.special import lpmv

# ---------------------------------------------------------------------------
# Fundamental Physical & Geodetic Constants (WGS 84 / IERS / CODATA 2018+)
# ---------------------------------------------------------------------------
MU_EARTH = 3.986004418e14        # m^3 s^-2 (WGS 84 geocentric gravitational constant)
R_EARTH_EQ = 6_378_137.0         # m (WGS 84 equatorial radius)
OMEGA_EARTH = 7.2921158553e-5    # rad s^-1 (IERS nominal sidereal rotation rate)
J2_EARTH = 1.08262668e-3         # dimensionless (EGM2008 zonal oblateness)
C_LIGHT = 299_792_458.0          # m s^-1 (exact SI speed of light)
H_PLANCK = 6.62607015e-34        # J s (exact SI Planck constant)
K_BOLTZMANN = 1.380649e-23       # J K^-1 (exact SI Boltzmann constant)
WIEN_B_UM_K = 2897.771955        # um K (CODATA Wien displacement constant)
R_SUN = 6.957e8                  # m (IAU nominal solar radius)
AU_M = 1.495978707e11            # m (exact IAU astronomical unit)
T_SUN_EFF = 5778.0               # K (effective solar photospheric temperature)

# EGM2008 fully normalized (Cbar_nm, Sbar_nm) equatorially active tesseral harmonics
# (degree n, order m with n - m even so P_nm(0) != 0).
EGM2008_TESSERAL_NORM: dict[tuple[int, int], tuple[float, float]] = {
    (2, 2): (2.43938357328e-6, -1.40027370386e-6),
    (3, 1): (2.03046201048e-6, 2.48200415857e-7),
    (3, 3): (7.21321757122e-7, 1.41434926193e-6),
    (4, 2): (3.50533469375e-7, 6.62728713246e-7),
    (4, 4): (-1.88541606328e-7, 3.08839948776e-7),
}


# ---------------------------------------------------------------------------
# 1. Geostationary Orbital Constants & Visibility Geometry
# ---------------------------------------------------------------------------
def geo_keplerian_constants() -> dict[str, float]:
    """Compute exact two-body geostationary orbital parameters and viewing limits."""
    t_sidereal_s = 2.0 * np.pi / OMEGA_EARTH
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    r_geo_j2_m = r_geo_m * (1.0 + 0.5 * J2_EARTH * (R_EARTH_EQ / r_geo_m) ** 2)
    h_geo_m = r_geo_m - R_EARTH_EQ
    v_geo_m_s = math.sqrt(MU_EARTH / r_geo_m)
    horizon_angle_deg = math.degrees(math.acos(R_EARTH_EQ / r_geo_m))
    visible_fraction = 0.5 * (1.0 - R_EARTH_EQ / r_geo_m)
    limb_slant_range_m = math.sqrt(r_geo_m**2 - R_EARTH_EQ**2)
    return {
        "T_sidereal_s": float(t_sidereal_s),
        "omega_earth_rad_s": float(OMEGA_EARTH),
        "r_geo_km": float(r_geo_m / 1e3),
        "r_geo_j2_km": float(r_geo_j2_m / 1e3),
        "h_geo_km": float(h_geo_m / 1e3),
        "v_geo_km_s": float(v_geo_m_s / 1e3),
        "horizon_angle_deg": float(horizon_angle_deg),
        "visible_fraction": float(visible_fraction),
        "nadir_light_time_s": float(h_geo_m / C_LIGHT),
        "limb_slant_range_km": float(limb_slant_range_m / 1e3),
        "limb_light_time_s": float(limb_slant_range_m / C_LIGHT),
    }


# ---------------------------------------------------------------------------
# 2. Earth's Triaxial Gravity Potential & Longitudinal Drift Acceleration
# ---------------------------------------------------------------------------
def _unnorm_factor(n: int, m: int) -> float:
    k = 1 if m == 0 else 2
    return math.sqrt(k * (2 * n + 1) * math.factorial(n - m) / math.factorial(n + m))


def _p_nm_geophys_equator(n: int, m: int) -> float:
    """Unnormalized geophysical associated Legendre function P_nm(sin 0) without Condon-Shortley."""
    return float(((-1) ** m) * lpmv(m, n, 0.0))


def geo_longitudinal_acceleration(
    lon_deg: np.ndarray | float,
    include_higher_order: bool = True,
) -> np.ndarray:
    """Compute GEO longitudinal drift acceleration d^2(lambda)/dt^2 in deg day^-2.

    Positive values accelerate the sub-satellite point eastward; negative values
    accelerate it westward (incorporating the Keplerian -3/r sign inversion).
    """
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    lam = np.radians(np.asarray(lon_deg, dtype=float))
    terms = (
        EGM2008_TESSERAL_NORM
        if include_higher_order
        else {(2, 2): EGM2008_TESSERAL_NORM[(2, 2)]}
    )
    a_lam = np.zeros_like(lam, dtype=float)
    for (n, m), (cbar, sbar) in terms.items():
        fac = _unnorm_factor(n, m)
        cnm, snm = cbar * fac, sbar * fac
        pnm0 = _p_nm_geophys_equator(n, m)
        a_lam += (
            (MU_EARTH / r_geo_m**2)
            * (R_EARTH_EQ / r_geo_m) ** n
            * m
            * pnm0
            * (-cnm * np.sin(m * lam) + snm * np.cos(m * lam))
        )
    ddot_rad_s2 = -3.0 / r_geo_m * a_lam
    return np.degrees(ddot_rad_s2) * (86_400.0**2)


def geo_effective_potential_norm(
    lon_deg: np.ndarray | float,
    include_higher_order: bool = True,
) -> np.ndarray:
    """Compute effective longitudinal drift potential V_eff(lambda) (normalized to [-1, 1]).

    Defined so that d^2(lambda)/dt^2 = -d(V_eff)/d(lambda), placing minima at the
    two stable gravity wells (~75 E and ~105 W) and maxima at the unstable saddles.
    """
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    lam = np.radians(np.asarray(lon_deg, dtype=float))
    terms = (
        EGM2008_TESSERAL_NORM
        if include_higher_order
        else {(2, 2): EGM2008_TESSERAL_NORM[(2, 2)]}
    )
    # Since ddot_lam = -(3/r^2) dU/dlam, effective potential V_eff = +(3/r^2) * U_tesseral
    u_tess = np.zeros_like(lam, dtype=float)
    for (n, m), (cbar, sbar) in terms.items():
        fac = _unnorm_factor(n, m)
        cnm, snm = cbar * fac, sbar * fac
        pnm0 = _p_nm_geophys_equator(n, m)
        u_tess += (
            (MU_EARTH / r_geo_m)
            * (R_EARTH_EQ / r_geo_m) ** n
            * pnm0
            * (cnm * np.cos(m * lam) + snm * np.sin(m * lam))
        )
    v_eff = (3.0 / r_geo_m**2) * u_tess
    peak = np.max(np.abs(v_eff))
    return v_eff / peak if peak > 0 else v_eff


def geo_equilibrium_longitudes(include_higher_order: bool = True) -> dict[str, list[float]]:
    """Find stable and unstable GEO equilibrium longitudes in degrees East [-180, 180]."""
    grid = np.linspace(-180.0, 180.0, 3601)
    acc = geo_longitudinal_acceleration(grid, include_higher_order=include_higher_order)
    stable: list[float] = []
    unstable: list[float] = []
    for i in range(len(grid) - 1):
        if acc[i] * acc[i + 1] < 0.0:
            root = float(
                brentq(
                    lambda x: float(
                        geo_longitudinal_acceleration(x, include_higher_order=include_higher_order)
                    ),
                    grid[i],
                    grid[i + 1],
                )
            )
            eps = 0.01
            slope = float(
                geo_longitudinal_acceleration(root + eps, include_higher_order=include_higher_order)
                - geo_longitudinal_acceleration(root - eps, include_higher_order=include_higher_order)
            ) / (2.0 * eps)
            if slope < 0.0:
                stable.append(root)
            else:
                unstable.append(root)
    return {"stable_deg_e": sorted(stable), "unstable_deg_e": sorted(unstable)}


def geo_annual_ew_delta_v(lon_deg: np.ndarray | float) -> np.ndarray:
    """Compute annual east-west station-keeping delta-v (m s^-1 yr^-1) at GEO longitude."""
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    ddot_deg_day2 = geo_longitudinal_acceleration(lon_deg, include_higher_order=True)
    ddot_rad_s2 = np.radians(ddot_deg_day2) / (86_400.0**2)
    a_lam = np.abs(ddot_rad_s2) * (r_geo_m / 3.0)
    seconds_per_year = 365.25 * 86_400.0
    return a_lam * seconds_per_year


# ---------------------------------------------------------------------------
# 3. Equinox Eclipse Duration Model
# ---------------------------------------------------------------------------
def geo_eclipse_duration_minutes(
    day_of_year: np.ndarray | float,
    mode: str = "cylindrical",
) -> np.ndarray:
    """Compute daily GEO Earth-shadow duration (minutes) as a function of day of year.

    Parameters
    ----------
    day_of_year : array-like or float
        Day of year in [1, 365].
    mode : {'umbra', 'cylindrical', 'penumbra'}
        Shadow geometry model: conical umbra (~67.3 min max), cylindrical shadow
        (~69.4 min max), or full penumbra-to-penumbra (~71.5 min max).
    """
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    t_sidereal_s = 2.0 * np.pi / OMEGA_EARTH

    doy = np.asarray(day_of_year, dtype=float)
    # Solar declination with Earth's obliquity and orbital eccentricity (perihelion ~ day 3, vernal equinox ~ day 80)
    e_orb = 0.0167086
    obliquity = math.radians(23.4393)
    mean_anom = 2.0 * np.pi * (doy - 3.0) / 365.2422
    mean_lon = 2.0 * np.pi * (doy - 80.0) / 365.2422
    ecliptic_lon = mean_lon + 2.0 * e_orb * np.sin(mean_anom)
    solar_dec = np.arcsin(np.sin(obliquity) * np.sin(ecliptic_lon))

    alpha_sun = math.radians(0.2666)  # mean solar angular radius at 1 AU
    psi_cyl = math.asin(R_EARTH_EQ / r_geo_m)
    if mode == "umbra":
        psi = psi_cyl - alpha_sun
    elif mode == "cylindrical":
        psi = psi_cyl
    elif mode == "penumbra":
        psi = psi_cyl + alpha_sun
    else:
        raise ValueError(f"Unsupported eclipse mode {mode!r}; expected umbra, cylindrical, or penumbra")

    in_eclipse = np.abs(solar_dec) < psi
    cos_half_angle = np.clip(np.cos(psi) / np.cos(solar_dec), -1.0, 1.0)
    duration_min = np.where(
        in_eclipse,
        (t_sidereal_s / np.pi) * np.arccos(cos_half_angle) / 60.0,
        0.0,
    )
    return duration_min


# ---------------------------------------------------------------------------
# 4. GTO -> GEO Orbit Raising & IADC Graveyard Disposal
# ---------------------------------------------------------------------------
def gto_to_geo_delta_v(site_lat_deg: float, perigee_alt_km: float = 200.0) -> dict[str, float]:
    """Compute Hohmann GTO -> GEO delta-v (km s^-1) assuming plane change at apogee."""
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    v_geo_m_s = math.sqrt(MU_EARTH / r_geo_m)
    r_p = R_EARTH_EQ + perigee_alt_km * 1e3
    a_t = 0.5 * (r_p + r_geo_m)
    v_leo = math.sqrt(MU_EARTH / r_p)
    v_p_gto = math.sqrt(MU_EARTH * (2.0 / r_p - 1.0 / a_t))
    v_a_gto = math.sqrt(MU_EARTH * (2.0 / r_geo_m - 1.0 / a_t))
    dv_perigee = v_p_gto - v_leo
    inc = math.radians(abs(site_lat_deg))
    dv_apogee = math.sqrt(
        v_geo_m_s**2 + v_a_gto**2 - 2.0 * v_geo_m_s * v_a_gto * math.cos(inc)
    )
    return {
        "dv_perigee_km_s": float(dv_perigee / 1e3),
        "dv_apogee_km_s": float(dv_apogee / 1e3),
        "dv_total_km_s": float((dv_perigee + dv_apogee) / 1e3),
    }


def iadc_graveyard_altitude_km(
    c_r: float = 1.3,
    area_to_mass_m2_kg: float = 0.025,
) -> dict[str, float]:
    """Compute IADC minimum GEO graveyard perigee increase (km) and transfer delta-v (m s^-1)."""
    r_geo_m = (MU_EARTH / OMEGA_EARTH**2) ** (1.0 / 3.0)
    v_geo_m_s = math.sqrt(MU_EARTH / r_geo_m)
    delta_h_km = 235.0 + 1000.0 * c_r * area_to_mass_m2_kg
    # Two-burn Hohmann transfer for small altitude increase: dv ~= (v_geo / 2) * (dh / r_geo)
    dv_min_m_s = 0.5 * v_geo_m_s * ((delta_h_km * 1e3) / r_geo_m)
    dv_300km_m_s = 0.5 * v_geo_m_s * (300e3 / r_geo_m)
    return {
        "delta_h_min_km": float(delta_h_km),
        "dv_min_m_s": float(dv_min_m_s),
        "dv_300km_m_s": float(dv_300km_m_s),
    }


# ---------------------------------------------------------------------------
# 5. Planck Physics & Radiative Transfer
# ---------------------------------------------------------------------------
def planck_spectral_radiance(
    wavelength_um: np.ndarray | float,
    temperature_k: float,
) -> np.ndarray:
    """Compute Planck blackbody spectral radiance B_lambda(T) in W m^-2 sr^-1 um^-1."""
    lam_m = np.asarray(wavelength_um, dtype=float) * 1e-6
    if np.any(lam_m <= 0.0) or temperature_k <= 0.0:
        raise ValueError("Wavelength and temperature must be strictly positive.")
    x = (H_PLANCK * C_LIGHT) / (lam_m * K_BOLTZMANN * temperature_k)
    # Prevent overflow for very large x (short wavelengths at terrestrial temperatures)
    with np.errstate(over="ignore", divide="ignore"):
        denom = np.where(x > 700.0, np.inf, np.expm1(np.minimum(x, 700.0)))
        b_m = (2.0 * H_PLANCK * C_LIGHT**2) / (lam_m**5 * denom)
    return b_m * 1e-6  # convert W m^-2 sr^-1 m^-1 -> W m^-2 sr^-1 um^-1


def brightness_temperature(
    wavelength_um: np.ndarray | float,
    radiance_w_m2_sr_um: np.ndarray | float,
) -> np.ndarray:
    """Invert Planck's law to compute brightness temperature T_b (K)."""
    lam_m = np.asarray(wavelength_um, dtype=float) * 1e-6
    rad_m = np.asarray(radiance_w_m2_sr_um, dtype=float) * 1e6
    if np.any(lam_m <= 0.0) or np.any(rad_m <= 0.0):
        raise ValueError("Wavelength and radiance must be strictly positive.")
    c1 = 2.0 * H_PLANCK * C_LIGHT**2
    c2 = (H_PLANCK * C_LIGHT) / K_BOLTZMANN
    return c2 / (lam_m * np.log1p(c1 / (lam_m**5 * rad_m)))


def wien_peak_wavelength_um(temperature_k: float) -> float:
    """Return Wien displacement peak wavelength (um) for a blackbody at temperature_k."""
    if temperature_k <= 0.0:
        raise ValueError("Temperature must be strictly positive.")
    return float(WIEN_B_UM_K / temperature_k)


def solar_thermal_crossover_um(
    albedo: float = 0.30,
    cos_solar_zenith: float = 0.70,
    earth_temp_k: float = 288.0,
) -> float:
    """Find crossover wavelength (um) where reflected solar radiance equals terrestrial emission."""
    dilution = (R_SUN / AU_M) ** 2

    def diff(lam_um: float) -> float:
        l_sol = albedo * dilution * float(planck_spectral_radiance(lam_um, T_SUN_EFF)) * cos_solar_zenith
        l_ter = float(planck_spectral_radiance(lam_um, earth_temp_k))
        return l_sol - l_ter

    return float(brentq(diff, 1.5, 8.0))


def schwarzschild_toa_radiance(
    wavelength_um: float,
    t_surface_k: float,
    t_layer_k: float,
    optical_depth: float,
    emissivity: float = 0.98,
) -> float:
    """Evaluate single-isothermal-layer Schwarzschild radiative transfer at nadir (W m^-2 sr^-1 um^-1)."""
    tau = max(float(optical_depth), 0.0)
    trans = math.exp(-tau)
    b_sfc = float(planck_spectral_radiance(wavelength_um, t_surface_k))
    b_atm = float(planck_spectral_radiance(wavelength_um, t_layer_k))
    # Neglect downwelling reflected term ((1-eps)*L_down*trans) for clean pedagogical closed form
    return float(emissivity * b_sfc * trans + (1.0 - trans) * b_atm)


def _schematic_atmospheric_transmittance(lam_um: np.ndarray) -> np.ndarray:
    """Construct a smooth pedagogical clear-sky atmospheric transmittance profile (0.3-20 um).

    Captures major molecular absorption bands (O3 Hartley/Chappuis, H2O near-IR and
    6.3 um ro-vibrational band, CO2 4.3 um and 15 um bands, O3 9.6 um band, and the
    8.5-12.5 um longwave window) for visual illustration alongside 16-band GEO channels.
    """
    # Baseline Rayleigh scattering attenuation in UV/blue
    tau = 0.012 * (0.55 / np.maximum(lam_um, 0.28)) ** 4

    # (center_um, half_width_um, peak_optical_depth, shape_power)
    bands = [
        # UV ozone cutoff
        (0.30, 0.030, 8.0, 2.0),
        # O2-A band & near-IR H2O absorption
        (0.76, 0.012, 0.45, 2.0),
        (0.94, 0.035, 0.70, 2.0),
        (1.13, 0.040, 0.85, 2.0),
        (1.38, 0.075, 4.5, 2.0),   # Strong cirrus H2O band (ABI Band 4)
        (1.88, 0.110, 5.0, 2.0),   # Strong H2O band
        (2.05, 0.045, 0.80, 2.0),  # CO2
        (2.70, 0.220, 7.5, 2.0),   # Major H2O + CO2 band
        (3.30, 0.100, 0.35, 2.0),  # CH4
        (4.32, 0.155, 8.0, 2.4),   # Strong CO2 4.3 um band
        (4.52, 0.095, 1.1, 2.0),   # N2O wing
        (6.25, 0.850, 6.5, 2.2),   # Strong H2O 6.3 um band (ABI Bands 8-10)
        (7.70, 0.300, 0.85, 2.0),  # CH4 / N2O / H2O wing
        (9.60, 0.280, 1.15, 2.0),  # Stratospheric O3 9.6 um band (ABI Band 12)
        (15.0, 1.500, 8.5, 2.4),   # Strong CO2 15 um band (ABI Band 16 at 13.3 um wing)
        (19.5, 2.000, 5.5, 2.0),   # Pure rotational H2O continuum
    ]
    for center, width, strength, power in bands:
        tau += strength * np.exp(-((np.abs(lam_um - center) / width) ** power))

    # Mild H2O continuum absorption increasing across dirty LWIR window (10.3 -> 12.3 um)
    tau += 0.05 + 0.18 * np.exp(-((lam_um - 12.3) / 1.5) ** 2)
    return np.exp(-tau)


# ---------------------------------------------------------------------------
# 6. Publication-Grade Figure Generation
# ---------------------------------------------------------------------------
def generate_figures(output_dir: Path | str = "figures") -> tuple[Path, Path]:
    """Generate both Chapter 1 publication-grade PNG figures at 300 DPI."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.5,
            "legend.fontsize": 8.8,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "axes.spines.top": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )

    # -----------------------------------------------------------------------
    # Figure 1.1: GEO Equinox Eclipses & Triaxial Gravity Drift (Two-Panel)
    # -----------------------------------------------------------------------
    fig1_path = out / "fig01_geo_eclipse_and_drift.png"
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.4), dpi=300)
    fig.subplots_adjust(wspace=0.30, left=0.06, right=0.94, top=0.86, bottom=0.18)

    # Panel (a): Daily eclipse duration vs day of year
    days = np.linspace(1, 365, 1461)
    dur_umb = geo_eclipse_duration_minutes(days, mode="umbra")
    dur_cyl = geo_eclipse_duration_minutes(days, mode="cylindrical")
    dur_pen = geo_eclipse_duration_minutes(days, mode="penumbra")

    ax1.fill_between(days, dur_umb, dur_pen, color="#56B4E9", alpha=0.35, label="Penumbra transition")
    ax1.fill_between(days, 0, dur_umb, color="#0072B2", alpha=0.22)
    ax1.plot(days, dur_pen, color="#56B4E9", lw=1.3, ls="--", label=f"Total w/ penumbra (max {dur_pen.max():.1f} min)")
    ax1.plot(days, dur_cyl, color="#0072B2", lw=2.0, label=f"Cylindrical shadow (max {dur_cyl.max():.1f} min)")
    ax1.plot(days, dur_umb, color="#003f6b", lw=1.3, ls=":", label=f"Full umbra (max {dur_umb.max():.1f} min)")

    # Equinox reference lines
    for eq_day, lbl, x_txt, ha_txt in [
        (80, "Vernal Equinox\n(~Mar 21)", 104, "left"),
        (266, "Autumnal Equinox\n(~Sep 23)", 242, "right"),
    ]:
        ax1.axvline(eq_day, color="#D55E00", lw=1.1, ls="-.", alpha=0.8)
        ax1.annotate(
            lbl,
            xy=(eq_day, 67.0),
            xytext=(x_txt, 66.0),
            color="#A04000",
            fontsize=8.0,
            ha=ha_txt,
            va="center",
            arrowprops=dict(arrowstyle="->", color="#D55E00", lw=0.8),
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5EB", edgecolor="#D55E00", lw=0.6),
        )

    ax1.annotate(
        "~45–46 day\neclipse seasons\n(2× per year)",
        xy=(102, 16),
        xytext=(172, 28),
        ha="center",
        fontsize=8.5,
        arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F4F6F8", edgecolor="#888888", lw=0.6),
    )

    ax1.set_xlim(1, 365)
    ax1.set_ylim(0, 96)
    ax1.set_xticks([1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335])
    ax1.set_xticklabels(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], fontsize=8.5)
    ax1.set_xlabel("Day of Year (Calendar Month)")
    ax1.set_ylabel("Daily Earth-Shadow Duration (minutes)")
    ax1.set_title("(a) Geostationary Equinox Eclipse Seasons")
    ax1.grid(True, alpha=0.28, ls="--")
    ax1.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, fontsize=7.6)

    # Panel (b): Triaxial gravity drift acceleration & effective potential
    lons = np.linspace(-180, 180, 721)
    acc = geo_longitudinal_acceleration(lons, include_higher_order=True)
    v_eff = geo_effective_potential_norm(lons, include_higher_order=True)
    eq = geo_equilibrium_longitudes(include_higher_order=True)

    ax2.axhline(0.0, color="#333333", lw=0.9)
    l1, = ax2.plot(lons, acc, color="#0072B2", lw=2.2, label=r"Drift acceleration $\ddot{\lambda}$ (EGM2008 deg 2–4)")
    ax2.fill_between(lons, 0, acc, where=(acc >= 0), color="#009E73", alpha=0.14)
    ax2.fill_between(lons, 0, acc, where=(acc < 0), color="#D55E00", alpha=0.14)

    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    l2, = ax2_r.plot(lons, v_eff, color="#666666", lw=1.4, ls="--", label="Effective triaxial potential $V_{\\mathrm{eff}}$ (norm.)")
    ax2_r.set_ylabel("Normalized Effective Potential $V_{\\mathrm{eff}}$", color="#555555")
    ax2_r.set_ylim(-1.60, 1.65)
    ax2_r.tick_params(axis="y", colors="#555555")

    # Mark stable wells & unstable saddles
    for s_lon in eq["stable_deg_e"]:
        ax2.scatter([s_lon], [0.0], color="#009E73", s=65, zorder=5, edgecolor="black", lw=0.8)
        hemi = f"{abs(s_lon):.1f}° W" if s_lon < 0 else f"{s_lon:.1f}° E"
        ax2.annotate(
            f"Stable well\n{hemi}",
            xy=(s_lon, 0.0),
            xytext=(s_lon, -0.00225),
            ha="center",
            va="top",
            fontsize=8.0,
            color="#00664B",
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#EEFAF5", edgecolor="#009E73", lw=0.6),
            arrowprops=dict(arrowstyle="->", color="#009E73", lw=1.0),
        )
    for u_lon in eq["unstable_deg_e"]:
        ax2.scatter([u_lon], [0.0], color="#D55E00", marker="D", s=55, zorder=5, edgecolor="black", lw=0.8)
        hemi = f"{abs(u_lon):.1f}° W" if u_lon < 0 else f"{u_lon:.1f}° E"
        x_off = u_lon - 16 if u_lon > 140 else u_lon - 4
        ax2.annotate(
            f"Unstable\n{hemi}",
            xy=(u_lon, 0.0),
            xytext=(x_off, 0.00210),
            ha="center",
            va="bottom",
            fontsize=8.0,
            color="#A04000",
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#FFF5EB", edgecolor="#D55E00", lw=0.6),
            arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.0),
        )

    # Mark representative operational meteorological satellite slots along top
    fleet_slots = [
        (-137.0, "G-18"),
        (-75.2, "G-19"),
        (0.0, "MTG"),
        (82.0, "I-3DS"),
        (105.0, "FY-4"),
        (140.7, "H-9"),
    ]
    for slon, sname in fleet_slots:
        ax2.axvline(slon, color="#888888", lw=0.65, ls=":", alpha=0.65)
        ax2.text(
            slon,
            0.00315,
            sname,
            ha="center",
            va="top",
            fontsize=7.3,
            color="#222222",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#EEF2F7", edgecolor="#99AACC", lw=0.5),
        )

    ax2.set_xlim(-180, 180)
    ax2.set_ylim(-0.00305, 0.00335)
    ax2.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax2.set_xticklabels(["180°", "120° W", "60° W", "0°", "60° E", "120° E", "180°"])
    ax2.set_xlabel("Sub-Satellite Longitude")
    ax2.set_ylabel(r"Longitudinal Drift Acceleration $\ddot{\lambda}$ (deg day$^{-2}$)", color="#005587")
    ax2.tick_params(axis="y", colors="#005587")
    ax2.set_title("(b) Earth Triaxial Gravity Wells & Fleet Slots")
    ax2.grid(True, alpha=0.28, ls="--")
    ax2.legend(
        handles=[l1, l2],
        loc="upper center",
        bbox_to_anchor=(0.50, -0.145),
        ncol=2,
        frameon=True,
        facecolor="white",
        framealpha=0.95,
        fontsize=7.8,
    )

    fig.suptitle(
        "Geostationary Orbital Perturbations: Equinox Eclipses and Triaxial Geopotential Drift",
        fontsize=12.5,
        fontweight="bold",
        y=0.96,
    )
    fig.savefig(fig1_path, dpi=300)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 1.2: Planck Blackbody Spectra & 16-Band GEO Imager Windows
    # -----------------------------------------------------------------------
    fig2_path = out / "fig01_geo_spectral_windows.png"
    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(12.2, 6.8), dpi=300, sharex=True, gridspec_kw={"height_ratios": [1.05, 1.15]}
    )
    fig.subplots_adjust(hspace=0.14, left=0.075, right=0.965, top=0.90, bottom=0.10)

    lam = np.geomspace(0.30, 20.0, 2400)
    b_sun = planck_spectral_radiance(lam, T_SUN_EFF)
    b_300 = planck_spectral_radiance(lam, 300.0)
    b_255 = planck_spectral_radiance(lam, 255.0)

    # Normalize each curve to its own peak so Wien peaks align cleanly with lambda_max
    b_sun_n = b_sun / np.max(b_sun)
    b_300_n = b_300 / np.max(b_300)
    b_255_n = b_255 / np.max(b_255)

    ax_top.plot(lam, b_sun_n, color="#E69F00", lw=2.3, label=f"Sun ({T_SUN_EFF:.0f} K, $\\lambda_{{\\max}} = {wien_peak_wavelength_um(T_SUN_EFF):.2f}\\;\\mu$m)")
    ax_top.fill_between(lam, 0, b_sun_n, color="#E69F00", alpha=0.16)
    ax_top.plot(lam, b_300_n, color="#D55E00", lw=2.1, label=f"Warm Earth Surface (300 K, $\\lambda_{{\\max}} = {wien_peak_wavelength_um(300.0):.2f}\\;\\mu$m)")
    ax_top.fill_between(lam, 0, b_300_n, color="#D55E00", alpha=0.13)
    ax_top.plot(lam, b_255_n, color="#0072B2", lw=2.0, ls="--", label=f"Mean Radiating Earth (255 K, $\\lambda_{{\\max}} = {wien_peak_wavelength_um(255.0):.2f}\\;\\mu$m)")

    # Shade visible spectrum and solar-thermal crossover zone
    ax_top.axvspan(0.38, 0.75, color="#F0E442", alpha=0.15)
    ax_top.text(0.53, 0.08, "VIS", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#7A6A00")

    ax_top.axvspan(3.5, 4.1, color="#CC79A7", alpha=0.18)
    ax_top.annotate(
        "Solar–Thermal\nCrossover\n(3.5–4.1 µm)",
        xy=(3.78, 0.14),
        xytext=(2.35, 0.44),
        ha="center",
        fontsize=8.4,
        color="#7A2454",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#9E3B74", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FDF2F8", edgecolor="#CC79A7", lw=0.7),
    )

    ax_top.set_ylim(0.0, 1.24)
    ax_top.set_ylabel("Normalized Planck Radiance\n$B_\\lambda(T) / B_{\\lambda,\\max}(T)$")
    ax_top.set_title("(a) Normalized Solar and Terrestrial Planck Blackbody Emission Spectra")
    ax_top.grid(True, which="both", alpha=0.25, ls="--")
    ax_top.legend(loc="upper center", bbox_to_anchor=(0.48, 0.99), ncol=1, frameon=True, facecolor="white", framealpha=0.95, fontsize=8.3)

    # Bottom panel: Schematic clear-sky atmospheric transmittance + 16 canonical GEO bands
    trans = _schematic_atmospheric_transmittance(lam)
    ax_bot.fill_between(lam, 0.0, trans, color="#4C72B0", alpha=0.22, label="Schematic clear-sky atmospheric transmittance")
    ax_bot.plot(lam, trans, color="#1F4E79", lw=1.6)

    # Canonical 16-band ABI/AHI/FCI wavelength centers (um) and spectral classes
    bands_16 = [
        (0.47, "VIS", "#0072B2"),
        (0.64, "VIS", "#0072B2"),
        (0.86, "NIR", "#009E73"),
        (1.38, "NIR", "#009E73"),
        (1.61, "SWIR", "#009E73"),
        (2.25, "SWIR", "#009E73"),
        (3.90, "SWIR Window", "#CC79A7"),
        (6.19, "H2O WV", "#56B4E9"),
        (6.93, "H2O WV", "#56B4E9"),
        (7.34, "H2O WV", "#56B4E9"),
        (8.44, "LWIR Window", "#D55E00"),
        (9.61, "O3", "#E69F00"),
        (10.35, "LWIR Window", "#D55E00"),
        (11.20, "LWIR Window", "#D55E00"),
        (12.30, "LWIR Window", "#D55E00"),
        (13.30, "CO2", "#8B4513"),
    ]
    for wl, _, col in bands_16:
        ax_bot.axvline(wl, color=col, lw=1.55, alpha=0.82)
        ax_bot.scatter([wl], [1.03], color=col, marker="v", s=28, clip_on=False, zorder=5)

    # Region annotations (carefully positioned to avoid any collisions)
    annotations = [
        (0.54, 0.22, "VIS\n0.47, 0.64", "#004D7A"),
        (1.12, 0.14, "NIR / Cirrus\n0.86, 1.38", "#00664B"),
        (1.92, 0.28, "SWIR\n1.61, 2.25", "#00664B"),
        (3.85, 0.16, "3.9 µm\nWindow\n(Fire/Fog)", "#7A2454"),
        (6.75, 0.42, "H₂O Vapor\n6.2 / 6.9 / 7.3 µm", "#005587"),
        (9.55, 0.11, "O₃\n9.6", "#996300"),
        (11.25, 0.34, "LWIR Window\n10.3–12.3 µm", "#A04000"),
        (14.5, 0.66, "CO₂\n13.3 µm\nwing", "#6B3410"),
    ]
    for x_pos, y_pos, txt, col in annotations:
        ax_bot.text(
            x_pos,
            y_pos,
            txt,
            ha="center",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col, alpha=0.90, lw=0.65),
        )

    # Label major opaque gas bands along the bottom
    ax_bot.text(2.70, 0.04, "H₂O/CO₂", ha="center", va="bottom", fontsize=7.2, color="#333333")
    ax_bot.text(4.30, 0.04, "CO₂", ha="center", va="bottom", fontsize=7.2, color="#333333")

    ax_bot.set_xscale("log")
    ax_bot.set_xlim(0.30, 20.0)
    ax_bot.set_xticks([0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0])
    ax_bot.set_xticklabels(["0.3", "0.5", "0.7", "1", "1.5", "2", "3", "4", "6", "8", "10", "12", "15", "20"])
    ax_bot.set_ylim(0.0, 1.08)
    ax_bot.set_xlabel(r"Wavelength $\lambda$ ($\mu$m, logarithmic scale)")
    ax_bot.set_ylabel("Clear-Sky Atmospheric\nTransmittance (schematic)")
    ax_bot.set_title("(b) Schematic Atmospheric Windows and 16-Band GEO Imager Channels (ABI / AHI / FCI)")
    ax_bot.grid(True, which="both", alpha=0.25, ls="--")

    fig.suptitle(
        "Electromagnetic Spectrum, Planck Emission, and Geostationary Weather Imager Bands",
        fontsize=12.5,
        fontweight="bold",
        y=0.96,
    )
    fig.savefig(fig2_path, dpi=300)
    plt.close(fig)

    return fig1_path, fig2_path


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Chapter 1 GEO orbital & radiative transfer calculations")
    parser.add_argument("--out-dir", default="figures", help="Output directory for generated PNG figures")
    args = parser.parse_args()

    consts = geo_keplerian_constants()
    eq = geo_equilibrium_longitudes(include_higher_order=True)
    f1, f2 = generate_figures(args.out_dir)

    print("Geostationary Keplerian constants:")
    print(f"  r_GEO = {consts['r_geo_km']:.2f} km (J2-adjusted: {consts['r_geo_j2_km']:.2f} km)")
    print(f"  h_GEO = {consts['h_geo_km']:.2f} km, v_GEO = {consts['v_geo_km_s']:.4f} km/s")
    print(f"  horizon = {consts['horizon_angle_deg']:.2f} deg, visible fraction = {consts['visible_fraction']*100:.2f}%")
    print(f"  nadir 1-way light time = {consts['nadir_light_time_s']:.4f} s")
    print(f"Triaxial equilibria (EGM2008 deg 2-4): stable={eq['stable_deg_e']}, unstable={eq['unstable_deg_e']}")
    print(f"Solar-thermal crossover (albedo=0.30, mu0=0.70, T=288 K) = {solar_thermal_crossover_um():.2f} um")
    print(f"Generated figures: {f1}, {f2}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
