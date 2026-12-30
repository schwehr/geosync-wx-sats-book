#!/usr/bin/env python3
"""Reproducible atmospheric sounding weighting functions & instrument comparison for Chapter 7.

Generates:
  - figures/fig07_sounding_weighting_functions.png

Implements clear-sky radiative-transfer weighting functions W(p) = -dT/d(ln p)
for tropospheric/stratospheric H2O (6.2/6.9/7.3 um) and CO2 (13.3-14.7 um)
absorption bands, band-averaged broadband versus narrowband hyperspectral
weighting-function broadening, Michelson Fourier-Transform Spectrometer (FTS)
optical-path-difference resolution physics, lightning 777.4 nm narrowband
signal-to-background gain, and GSICS double-difference inter-calibration.

Runs completely offline with numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

# Standard atmosphere constants (U.S. Standard Atmosphere 1976)
P0_HPA = 1013.25          # Sea-level standard pressure (hPa)
T0_K = 288.15             # Sea-level standard temperature (K)
LAPSE_K_KM = 6.5          # Tropospheric lapse rate (K km^-1)
Z_TROP_KM = 11.0          # Tropopause altitude (km)
T_TROP_K = 216.65         # Isothermal lower stratosphere temperature (K)
P_TROP_HPA = 226.3206     # Pressure at 11 km tropopause (hPa)
G0_M_S2 = 9.80665         # Standard gravity (m s^-2)
R_DRY_J_KG_K = 287.05287  # Specific gas constant for dry air (J kg^-1 K^-1)
H_STRAT_KM = (R_DRY_J_KG_K * T_TROP_K / G0_M_S2) / 1000.0  # ~6.3416 km


def standard_atmosphere_altitude_km(pressure_hpa: float | np.ndarray) -> np.ndarray | float:
    """Convert atmospheric pressure (hPa) to U.S. Standard Atmosphere altitude (km).

    Valid from the surface (1013.25 hPa, 0 km) through the lower/mid stratosphere
    (~10 hPa, ~31 km) using exact tropospheric lapse-rate and isothermal
    stratospheric hypsometric equations.
    """
    scalar = np.isscalar(pressure_hpa)
    p = np.asarray(pressure_hpa, dtype=float)
    if np.any(p <= 0):
        raise ValueError("pressure_hpa must be strictly positive")

    exponent = R_DRY_J_KG_K * (LAPSE_K_KM / 1000.0) / G0_M_S2
    z_tropo = (T0_K / LAPSE_K_KM) * (1.0 - np.power(p / P0_HPA, exponent))
    z_strat = Z_TROP_KM - H_STRAT_KM * np.log(p / P_TROP_HPA)
    z = np.where(p >= P_TROP_HPA, z_tropo, z_strat)
    return float(z) if scalar else z


def standard_atmosphere_pressure_hpa(altitude_km: float | np.ndarray) -> np.ndarray | float:
    """Convert altitude (km) to U.S. Standard Atmosphere pressure (hPa)."""
    scalar = np.isscalar(altitude_km)
    z = np.asarray(altitude_km, dtype=float)
    exponent = G0_M_S2 / (R_DRY_J_KG_K * (LAPSE_K_KM / 1000.0))
    p_tropo = P0_HPA * np.power(np.maximum(1.0 - (LAPSE_K_KM * z) / T0_K, 1e-9), exponent)
    p_strat = P_TROP_HPA * np.exp(-(z - Z_TROP_KM) / H_STRAT_KM)
    p = np.where(z <= Z_TROP_KM, p_tropo, p_strat)
    return float(p) if scalar else p


def clear_sky_transmittance(
    pressure_hpa: float | np.ndarray,
    tau_surface: float,
    pressure_exponent: float = 2.0,
    view_zenith_deg: float = 0.0,
) -> np.ndarray | float:
    """Compute clear-sky top-of-atmosphere (TOA) to pressure-level transmittance.

    Uses the power-law vertical optical-depth parameterization:
        tau(p) = (tau_surface / cos(theta)) * (p / p0)^n
        T(p)   = exp(-tau(p))
    where n ~ 2.0 for pressure-broadened well-mixed CO2 (15 um) lines and
    n ~ 3.5-4.0 for strongly height-decaying tropospheric H2O (6.2-7.3 um).
    """
    if tau_surface <= 0.0:
        raise ValueError("tau_surface must be positive")
    if pressure_exponent <= 0.0:
        raise ValueError("pressure_exponent must be positive")
    if not (0.0 <= view_zenith_deg < 85.0):
        raise ValueError("view_zenith_deg must be in [0, 85)")

    scalar = np.isscalar(pressure_hpa)
    p = np.asarray(pressure_hpa, dtype=float)
    mu = math.cos(math.radians(view_zenith_deg))
    tau = (tau_surface / mu) * np.power(p / P0_HPA, pressure_exponent)
    trans = np.exp(-tau)
    return float(trans) if scalar else trans


def weighting_function_lnp(
    pressure_hpa: np.ndarray,
    tau_surface: float,
    pressure_exponent: float = 2.0,
    view_zenith_deg: float = 0.0,
    normalize: bool = True,
) -> np.ndarray:
    """Compute clear-sky radiative weighting function W(p) = -dT/d(ln p).

    Analytically:
        W(p) = n * tau(p) * exp(-tau(p)),
    which peaks strictly at tau(p_peak) = 1.0 (unit optical depth from TOA).
    """
    p = np.asarray(pressure_hpa, dtype=float)
    mu = math.cos(math.radians(view_zenith_deg))
    tau = (tau_surface / mu) * np.power(p / P0_HPA, pressure_exponent)
    w = pressure_exponent * tau * np.exp(-tau)
    if normalize and np.max(w) > 0.0:
        w = w / np.max(w)
    return w


def band_averaged_weighting_function(
    pressure_hpa: np.ndarray,
    tau_center: float,
    pressure_exponent: float = 2.0,
    spectral_spread_dex: float = 0.75,
    n_sub: int = 51,
    view_zenith_deg: float = 0.0,
    normalize: bool = True,
) -> np.ndarray:
    """Model a broadband channel's weighting function averaged over line strengths.

    Integrating transmittance across a broad bandpass (20-80 cm^-1) blends
    strong line centers (large tau, peaking high) with weak line wings
    (small tau, peaking low), systematically broadening the vertical FWHM
    compared to a 0.625 cm^-1 hyperspectral FTS channel.
    """
    p = np.asarray(pressure_hpa, dtype=float)
    if spectral_spread_dex <= 0.0:
        return weighting_function_lnp(
            p, tau_center, pressure_exponent, view_zenith_deg, normalize=normalize
        )

    # Gauss-Hermite-like uniform quadrature over log10(tau) ~ N(log10(tau_center), sigma^2)
    z_grid = np.linspace(-3.0, 3.0, n_sub)
    pdf = np.exp(-0.5 * z_grid**2)
    pdf /= np.sum(pdf)

    w_avg = np.zeros_like(p, dtype=float)
    for z_val, weight in zip(z_grid, pdf):
        tau_i = tau_center * (10.0 ** (spectral_spread_dex * z_val))
        w_avg += weight * weighting_function_lnp(
            p, tau_i, pressure_exponent, view_zenith_deg, normalize=False
        )
    if normalize and np.max(w_avg) > 0.0:
        w_avg = w_avg / np.max(w_avg)
    return w_avg


def weighting_function_fwhm_km(
    pressure_hpa: np.ndarray,
    weights: np.ndarray,
) -> dict[str, float]:
    """Compute peak pressure (hPa), peak altitude (km), and vertical FWHM (km)."""
    p = np.asarray(pressure_hpa, dtype=float)
    w = np.asarray(weights, dtype=float)
    order = np.argsort(p)  # ascending pressure (top of atmosphere -> surface)
    p = p[order]
    w = w[order]
    z = np.asarray(standard_atmosphere_altitude_km(p), dtype=float)

    peak_idx = int(np.argmax(w))
    peak_w = float(w[peak_idx])
    half_w = 0.5 * peak_w

    # Upper crossing (lower pressure / higher altitude: indices <= peak_idx)
    upper_z = float(z[0])
    for i in range(peak_idx, 0, -1):
        if w[i - 1] <= half_w <= w[i]:
            frac = (half_w - w[i - 1]) / max(w[i] - w[i - 1], 1e-12)
            upper_z = float(z[i - 1] + frac * (z[i] - z[i - 1]))
            break

    # Lower crossing (higher pressure / lower altitude: indices >= peak_idx)
    lower_z = float(z[-1])
    for i in range(peak_idx, len(w) - 1):
        if w[i + 1] <= half_w <= w[i]:
            frac = (half_w - w[i + 1]) / max(w[i] - w[i + 1], 1e-12)
            lower_z = float(z[i + 1] + frac * (z[i] - z[i + 1]))
            break

    return {
        "peak_pressure_hpa": float(p[peak_idx]),
        "peak_altitude_km": float(z[peak_idx]),
        "upper_half_km": upper_z,
        "lower_half_km": lower_z,
        "fwhm_km": float(upper_z - lower_z),
    }


def fts_spectral_resolution_cm1(
    max_opd_cm: float,
    apodization: str = "boxcar",
) -> dict[str, float]:
    """Compute Michelson FTS spectral sampling interval and FWHM resolution (cm^-1).

    For maximum optical path difference delta_max (cm):
      - Unapodized spectral sampling interval: delta_nu = 1 / (2 * delta_max)
      - Boxcar (sinc) ILS FWHM:                1.2067 / (2 * delta_max)
      - Hamming apodized ILS FWHM:             1.8152 / (2 * delta_max)
      - Blackman-Harris (3-term) ILS FWHM:     2.27   / (2 * delta_max)
    """
    if max_opd_cm <= 0.0:
        raise ValueError("max_opd_cm must be strictly positive")

    sampling_cm1 = 1.0 / (2.0 * max_opd_cm)
    factors = {
        "boxcar": 1.2067,
        "hamming": 1.8152,
        "blackman_harris": 2.27,
    }
    key = apodization.lower()
    if key not in factors:
        raise ValueError(f"Unsupported apodization {apodization!r}; choose from {sorted(factors)}")

    return {
        "max_opd_cm": float(max_opd_cm),
        "sampling_cm1": float(sampling_cm1),
        "fwhm_cm1": float(factors[key] * sampling_cm1),
    }


def spectral_resolving_power(
    wavenumber_cm1: float,
    delta_wavenumber_cm1: float,
) -> float:
    """Compute dimensionless spectral resolving power R = nu / delta_nu = lambda / delta_lambda."""
    if wavenumber_cm1 <= 0.0 or delta_wavenumber_cm1 <= 0.0:
        raise ValueError("Wavenumber and spectral interval must be positive")
    return float(wavenumber_cm1 / delta_wavenumber_cm1)


def lightning_snr_passband_gain(
    solar_spectral_radiance_w_m2_sr_nm: float,
    flash_radiance_w_m2_sr: float,
    passband_nm: float,
) -> dict[str, float]:
    """Compute daytime sunlit-cloud background radiance vs. 777.4 nm lightning flash ratio.

    Illustrates why GEO lightning mappers (GLM, LI, LMI) employ ultra-narrow
    ~1-2 nm interference filters centered on the atomic-oxygen OI 777.4 nm
    triplet: narrowing the passband cuts reflected solar continuum linearly
    while transmitting nearly 100% of the narrow ~0.1 nm lightning emission line.
    """
    if passband_nm <= 0.0 or solar_spectral_radiance_w_m2_sr_nm <= 0.0:
        raise ValueError("passband_nm and solar_spectral_radiance must be positive")
    background_radiance = solar_spectral_radiance_w_m2_sr_nm * passband_nm
    contrast_ratio = flash_radiance_w_m2_sr / background_radiance
    return {
        "passband_nm": float(passband_nm),
        "background_radiance_w_m2_sr": float(background_radiance),
        "signal_to_background_ratio": float(contrast_ratio),
    }


def gsics_double_difference(
    geo_obs_k: float,
    leo_ref_k: float,
    geo_rtm_k: float,
    leo_rtm_k: float,
) -> float:
    """Compute GSICS double-difference GEO-minus-LEO calibration bias (K).

    Delta_Tb = (Tb_GEO^obs - Tb_GEO^RTM) - (Tb_LEO^obs - Tb_LEO^RTM),
    canceling common-mode radiative-transfer model (RTM) and atmospheric-state
    errors while preserving exact spectral-response-function (SRF) differences.
    """
    return float((geo_obs_k - geo_rtm_k) - (leo_ref_k - leo_rtm_k))


# Representative clear-sky channel parameters for Panel (a)
# tau_surface chosen so p_peak = p0 * (1 / tau_surface)^(1 / n) matches
# standard clear-sky nadir weighting-function peaks in the US Standard Atmosphere.
PANEL_A_CHANNELS: list[dict[str, Any]] = [
    # H2O 6.2-7.3 um water-vapor channels (n = 3.6)
    {
        "label": "H2O 6.2 um (upper trop.)",
        "gas": "H2O",
        "wavelength_um": 6.2,
        "wavenumber_cm1": 1613.0,
        "tau_surface": (P0_HPA / 320.0) ** 3.6,
        "n": 3.6,
        "color": "#084594",
        "ls": "--",
    },
    {
        "label": "H2O 6.9 um (mid-trop.)",
        "gas": "H2O",
        "wavelength_um": 6.9,
        "wavenumber_cm1": 1449.0,
        "tau_surface": (P0_HPA / 470.0) ** 3.6,
        "n": 3.6,
        "color": "#2171b5",
        "ls": "--",
    },
    {
        "label": "H2O 7.3 um (low-mid trop.)",
        "gas": "H2O",
        "wavelength_um": 7.3,
        "wavenumber_cm1": 1370.0,
        "tau_surface": (P0_HPA / 640.0) ** 3.6,
        "n": 3.6,
        "color": "#6baed6",
        "ls": "--",
    },
    # CO2 13.3-14.7 um temperature sounding channels (n = 2.0 trop., 1.85 strat.)
    {
        "label": "CO2 13.3 um (752 cm^-1)",
        "gas": "CO2",
        "wavelength_um": 13.3,
        "wavenumber_cm1": 752.0,
        "tau_surface": (P0_HPA / 780.0) ** 2.0,
        "n": 2.0,
        "color": "#fd8d3c",
        "ls": "-",
    },
    {
        "label": "CO2 13.7 um (730 cm^-1)",
        "gas": "CO2",
        "wavelength_um": 13.7,
        "wavenumber_cm1": 730.0,
        "tau_surface": (P0_HPA / 520.0) ** 2.0,
        "n": 2.0,
        "color": "#e6550d",
        "ls": "-",
    },
    {
        "label": "CO2 14.1 um (709 cm^-1)",
        "gas": "CO2",
        "wavelength_um": 14.1,
        "wavenumber_cm1": 709.0,
        "tau_surface": (P0_HPA / 260.0) ** 2.0,
        "n": 2.0,
        "color": "#cb181d",
        "ls": "-",
    },
    {
        "label": "CO2 14.5 um (690 cm^-1)",
        "gas": "CO2",
        "wavelength_um": 14.5,
        "wavenumber_cm1": 690.0,
        "tau_surface": (P0_HPA / 115.0) ** 1.85,
        "n": 1.85,
        "color": "#99000d",
        "ls": "-",
    },
    {
        "label": "CO2 14.7 um (680 cm^-1, strat.)",
        "gas": "CO2",
        "wavelength_um": 14.7,
        "wavenumber_cm1": 680.0,
        "tau_surface": (P0_HPA / 48.0) ** 1.85,
        "n": 1.85,
        "color": "#6a0177",
        "ls": "-",
    },
]

# Master sounding-capability catalog for Panel (b)
# Resolving power R = 700 cm^-1 / delta_nu evaluated in the 15 um CO2 sounding band.
SOUNDING_INSTRUMENT_CATALOG: list[dict[str, Any]] = [
    {
        "id": "geo_imager",
        "label": "GEO Broadband Imagers\n(ABI / AHI / FCI / AGRI)",
        "epoch": "Broadband Imager",
        "orbit": "GEO",
        "ir_channels": 10,
        "delta_nu_cm1": 32.0,
        "resolving_power": spectral_resolving_power(700.0, 32.0),
        "vert_res_t_km": 5.0,
        "nadir_km": 2.0,
        "status": "Operational",
    },
    {
        "id": "goes_vas",
        "label": "GOES-4–7 VAS",
        "epoch": "Filter-Wheel Sounder",
        "orbit": "GEO",
        "ir_channels": 12,
        "delta_nu_cm1": 18.0,
        "resolving_power": spectral_resolving_power(700.0, 18.0),
        "vert_res_t_km": 3.7,
        "nadir_km": 14.0,
        "status": "Legacy (1980–1996)",
    },
    {
        "id": "goes_ip_sounder",
        "label": "GOES-8–15 Sounder\n& INSAT-3D/3DR/3DS",
        "epoch": "Filter-Wheel Sounder",
        "orbit": "GEO",
        "ir_channels": 18,
        "delta_nu_cm1": 15.0,
        "resolving_power": spectral_resolving_power(700.0, 15.0),
        "vert_res_t_km": 3.0,
        "nadir_km": 10.0,
        "status": "Legacy / INSAT Op.",
    },
    {
        "id": "fy4a_giirs",
        "label": "FY-4A GIIRS (1,650 ch, 16 km)",
        "epoch": "Hyperspectral GEO FTS",
        "orbit": "GEO",
        "ir_channels": 1650,
        "delta_nu_cm1": 0.625,
        "resolving_power": spectral_resolving_power(700.0, 0.625),
        "vert_res_t_km": 1.35,
        "nadir_km": 16.0,
        "status": "Retired Oct 2026",
    },
    {
        "id": "fy4bc_giirs",
        "label": "FY-4B GIIRS-2 (1,682 ch, 12 km; 4C GIIRS-3 ~1,730 ch, 8 km)",
        "epoch": "Hyperspectral GEO FTS",
        "orbit": "GEO",
        "ir_channels": 1682,
        "delta_nu_cm1": 0.625,
        "resolving_power": spectral_resolving_power(700.0, 0.625),
        "vert_res_t_km": 1.18,
        "nadir_km": 12.0,
        "status": "Operational",
    },
    {
        "id": "mtgs1_irs",
        "label": "MTG-S1 IRS (1,960 ch, 4 km, Op. Oct 2026)",
        "epoch": "Hyperspectral GEO FTS",
        "orbit": "GEO",
        "ir_channels": 1960,
        "delta_nu_cm1": 0.625,
        "resolving_power": spectral_resolving_power(700.0, 0.625),
        "vert_res_t_km": 1.00,
        "nadir_km": 4.0,
        "status": "Operational Oct 2026",
    },
    {
        "id": "ghms_gxs",
        "label": "Himawari-10 GHMS (FY2030*)\n& GeoXO GXS (2032+*)",
        "epoch": "Hyperspectral GEO FTS (Planned)",
        "orbit": "GEO",
        "ir_channels": 1550,
        "delta_nu_cm1": 0.625,
        "resolving_power": spectral_resolving_power(700.0, 0.625),
        "vert_res_t_km": 1.02,
        "nadir_km": 4.0,
        "status": "Preliminary Target",
    },
    {
        "id": "leo_cris",
        "label": "JPSS CrIS (2,211 ch, LEO ref.)",
        "epoch": "LEO GSICS Reference",
        "orbit": "LEO",
        "ir_channels": 2211,
        "delta_nu_cm1": 0.625,
        "resolving_power": spectral_resolving_power(700.0, 0.625),
        "vert_res_t_km": 0.95,
        "nadir_km": 14.0,
        "status": "LEO Reference",
    },
    {
        "id": "leo_iasi",
        "label": "Metop IASI (8,461 ch, LEO ref.)",
        "epoch": "LEO GSICS Reference",
        "orbit": "LEO",
        "ir_channels": 8461,
        "delta_nu_cm1": 0.25,
        "resolving_power": spectral_resolving_power(700.0, 0.25),
        "vert_res_t_km": 0.85,
        "nadir_km": 12.0,
        "status": "LEO Reference",
    },
]


def plot_sounding_weighting_functions(
    output_path: Path = Path("figures/fig07_sounding_weighting_functions.png"),
) -> Path:
    """Generate the two-panel Chapter 7 sounding physics & instrument comparison figure."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.6), dpi=220)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.145, wspace=0.29)

    # ------------------------------------------------------------------
    # Panel (a): Normalized weighting functions W(p) = -dT/d(ln p)
    # ------------------------------------------------------------------
    pressures = np.geomspace(12.0, P0_HPA, 600)

    # First draw broadband 13.7 um envelope to show broadening vs narrowband FTS
    tau_137 = (P0_HPA / 520.0) ** 2.0
    w_broad = band_averaged_weighting_function(
        pressures, tau_137, pressure_exponent=2.0, spectral_spread_dex=0.75, normalize=True
    )
    w_narrow = weighting_function_lnp(pressures, tau_137, pressure_exponent=2.0, normalize=True)
    fwhm_broad = weighting_function_fwhm_km(pressures, w_broad)["fwhm_km"]
    fwhm_narrow = weighting_function_fwhm_km(pressures, w_narrow)["fwhm_km"]

    ax1.fill_betweenx(
        pressures, 0.0, w_broad, color="#fdd0a2", alpha=0.35, zorder=1,
    )
    ax1.plot(w_broad, pressures, color="#d94801", ls=":", lw=1.6, zorder=2)

    # Direct peak labels placed neatly in right margin (x > 1.03)
    direct_labels = {
        14.7: "CO₂ 14.7 µm (680 cm⁻¹)",
        14.5: "CO₂ 14.5 µm (690 cm⁻¹)",
        14.1: "CO₂ 14.1 µm (709 cm⁻¹)",
        6.2: "H₂O 6.2 µm (upper trop.)",
        6.9: "H₂O 6.9 µm (mid-trop.)",
        13.7: f"CO₂ 13.7 µm FTS (FWHM {fwhm_narrow:.1f} km)",
        7.3: "H₂O 7.3 µm (low-mid trop.)",
        13.3: "CO₂ 13.3 µm (752 cm⁻¹)",
    }
    # Slight vertical pressure nudges (multiplicative) where 6.9 um (470 hPa) & 13.7 um (520 hPa) are close
    p_nudge = {
        6.2: 0.96,
        6.9: 0.92,
        13.7: 1.06,
        7.3: 0.98,
        13.3: 1.03,
    }

    for ch in PANEL_A_CHANNELS:
        w = weighting_function_lnp(
            pressures, ch["tau_surface"], pressure_exponent=ch["n"], normalize=True
        )
        lw = 2.25 if ch["wavelength_um"] == 13.7 else 1.75
        ax1.plot(w, pressures, color=ch["color"], ls=ch["ls"], lw=lw, zorder=4)
        peak_p = float(pressures[int(np.argmax(w))])
        lbl_p = peak_p * p_nudge.get(ch["wavelength_um"], 1.0)
        ax1.annotate(
            direct_labels[ch["wavelength_um"]],
            xy=(1.00, peak_p),
            xytext=(1.055, lbl_p),
            ha="left",
            va="center",
            fontsize=7.6,
            fontweight="bold" if ch["wavelength_um"] == 13.7 else "normal",
            color=ch["color"],
            arrowprops=dict(arrowstyle="-", color=ch["color"], lw=0.7, alpha=0.75),
            zorder=5,
        )

    # Tropopause marker
    ax1.axhline(P_TROP_HPA, color="#555555", ls="-.", lw=1.0, alpha=0.75, zorder=2)
    ax1.text(
        1.64, P_TROP_HPA * 0.92, "Tropopause (~226 hPa / 11 km)",
        ha="right", va="bottom", fontsize=7.6, color="#444444", style="italic",
    )

    # Compact 3-item style legend in top-right open area above 14.7 um peak
    a_handles = [
        Line2D([0], [0], color="#cb181d", lw=2.0, ls="-", label=r"$\mathrm{CO_2}$ 15 µm narrowband FTS"),
        Line2D([0], [0], color="#2171b5", lw=1.8, ls="--", label=r"$\mathrm{H_2O}$ 6.2–7.3 µm water vapor"),
        Line2D([0], [0], color="#d94801", lw=1.6, ls=":", label=f"Broadband 13.7 µm (FWHM ≈ {fwhm_broad:.1f} km)"),
    ]
    ax1.legend(
        handles=a_handles, loc="upper right", frameon=True, framealpha=0.94,
        edgecolor="#cccccc", fontsize=7.5, handlelength=2.0, borderpad=0.4,
    )

    ax1.set_yscale("log")
    ax1.set_ylim(P0_HPA, 14.0)
    ax1.set_xlim(0.0, 1.68)
    ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    yticks_p = [1000, 700, 500, 300, 200, 100, 50, 20]
    ax1.set_yticks(yticks_p)
    ax1.set_yticklabels([str(p) for p in yticks_p])
    ax1.set_xlabel(r"Normalized Clear-Sky Weighting Function $W(p) / W_{\max}$")
    ax1.set_ylabel("Atmospheric Pressure $p$ (hPa)")
    ax1.set_title("(a) Clear-Sky H₂O and CO₂ Weighting Functions (Nadir)", fontweight="bold", pad=10)
    ax1.grid(True, which="major", ls=":", lw=0.6, color="#bbbbbb", alpha=0.8)

    # Right secondary altitude axis (km)
    ax1_r = ax1.twinx()
    ax1_r.set_yscale("log")
    ax1_r.set_ylim(ax1.get_ylim())
    alt_ticks_km = [0, 3, 6, 9, 12, 16, 20, 26]
    alt_pressures = [float(standard_atmosphere_pressure_hpa(z)) for z in alt_ticks_km]
    ax1_r.set_yticks(alt_pressures)
    ax1_r.set_yticklabels([f"{z}" for z in alt_ticks_km])
    ax1_r.set_ylabel("Approx. Standard Altitude $z$ (km)", color="#333333")

    # ------------------------------------------------------------------
    # Panel (b): Spectral Resolving Power R vs Vertical Temperature Resolution
    # ------------------------------------------------------------------
    ax2.axhspan(4.15, 6.0, color="#fee8c8", alpha=0.45, zorder=0)
    ax2.axhspan(2.35, 4.15, color="#e0ecf4", alpha=0.50, zorder=0)
    ax2.axhspan(0.55, 1.65, color="#e5f5e0", alpha=0.55, zorder=0)

    ax2.text(12.2, 5.74, "Broadband Imager Regime\n(bulk cloud / layer sensing)", va="top", fontsize=7.6, color="#8c510a", style="italic")
    ax2.text(12.2, 4.04, "Filter-Wheel Sounder Regime (12–18 IR ch)", va="top", fontsize=7.6, color="#2b5c8f", style="italic")
    ax2.text(12.2, 1.56, "Hyperspectral FTS Regime (~1,550–8,461 ch; ~1 km)", va="top", fontsize=7.6, color="#1b7837", style="italic")

    # Vertical dashed guide at the 0.625 cm^-1 FTS sweet spot (R = 1120 at 700 cm^-1)
    ax2.axvline(1120.0, color="#238b45", ls="--", lw=1.1, alpha=0.65, zorder=1)
    ax2.text(
        980.0, 3.30,
        "FTS Sweet Spot:\n" + r"$\delta_{\max}=0.8\;\mathrm{cm}$" + "\n" + r"$\Delta\tilde{\nu}=0.625\;\mathrm{cm^{-1}}$" + "\n($R = 1{,}120$)",
        ha="right", va="center", fontsize=7.6, color="#1b7837",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#a1d99b", alpha=0.94),
    )

    # Trend envelope curve guiding the eye from broadband to hyperspectral
    r_curve = np.geomspace(15.0, 3500.0, 200)
    dz_curve = 0.80 + 4.35 * np.power(r_curve / 20.0, -0.62)
    ax2.plot(r_curve, dz_curve, color="#777777", ls="-", lw=1.2, alpha=0.55, zorder=2)

    style_map = {
        "Broadband Imager": dict(color="#d95f02", marker="s", s=95, edgecolors="#4d2200"),
        "Filter-Wheel Sounder": dict(color="#386cb0", marker="D", s=95, edgecolors="#0b2545"),
        "Hyperspectral GEO FTS": dict(color="#1b9e77", marker="o", s=115, edgecolors="#083d2e"),
        "Hyperspectral GEO FTS (Planned)": dict(color="#66c2a5", marker="o", s=115, edgecolors="#083d2e"),
        "LEO GSICS Reference": dict(color="#7570b3", marker="^", s=105, edgecolors="#2a245c"),
    }

    # Explicit data-coordinate label anchors (x, y, ha) ensuring zero overlap & zero clipping
    ann_data_pos = {
        "geo_imager": (31.0, 4.78, "left"),
        "goes_vas": (56.0, 3.55, "left"),
        "goes_ip_sounder": (70.0, 2.75, "left"),
        "fy4a_giirs": (560.0, 2.22, "right"),
        "fy4bc_giirs": (520.0, 1.80, "right"),
        "mtgs1_irs": (520.0, 0.78, "right"),
        "ghms_gxs": (1360.0, 2.40, "left"),
        "leo_cris": (1380.0, 1.75, "left"),
        "leo_iasi": (2800.0, 1.28, "center"),
    }

    # Slight horizontal offset (<5% on log axis) for co-located R=1120 points so all markers are clearly visible
    x_visual_scale = {
        "fy4a_giirs": 0.94,
        "fy4bc_giirs": 0.98,
        "mtgs1_irs": 1.00,
        "ghms_gxs": 1.06,
        "leo_cris": 1.03,
    }

    short_labels = {
        "geo_imager": "GEO Broadband Imagers\n(ABI / AHI / FCI / AGRI)",
        "goes_vas": "GOES-4–7 VAS (12 IR ch)",
        "goes_ip_sounder": "GOES-8–15 & INSAT-3D/3DR/3DS\nSounders (18 IR ch, 10 km)",
        "fy4a_giirs": "FY-4A GIIRS\n(1,650 ch, 16 km)",
        "fy4bc_giirs": "FY-4B GIIRS-2 (1,682 ch, 12 km)\n& FY-4C GIIRS-3 (~1,730 ch, 8 km)",
        "mtgs1_irs": "MTG-S1 IRS\n(1,960 ch, 4 km, Op. Oct 2026)",
        "ghms_gxs": "Himawari-10 GHMS (FY2030*)\n& GeoXO GXS (2032+*)",
        "leo_cris": "JPSS CrIS (2,211 ch, LEO ref.)",
        "leo_iasi": "Metop IASI\n(8,461 ch, LEO ref.)",
    }

    for item in SOUNDING_INSTRUMENT_CATALOG:
        st = style_map[item["epoch"]]
        rx = item["resolving_power"] * x_visual_scale.get(item["id"], 1.0)
        ry = item["vert_res_t_km"]
        hatch = "//" if "Planned" in item["epoch"] else None
        ax2.scatter(
            rx, ry, c=st["color"], marker=st["marker"], s=st["s"],
            edgecolors=st["edgecolors"], linewidths=1.1, hatch=hatch, zorder=5,
        )
        tx, ty, ha = ann_data_pos[item["id"]]
        ax2.annotate(
            short_labels[item["id"]],
            xy=(rx, ry),
            xytext=(tx, ty),
            textcoords="data",
            ha=ha,
            va="center",
            fontsize=7.4,
            fontweight="bold" if item["id"] in {"mtgs1_irs", "fy4bc_giirs", "ghms_gxs"} else "normal",
            color="#111111",
            arrowprops=dict(arrowstyle="-", color="#555555", lw=0.75, shrinkA=1, shrinkB=4),
            zorder=6,
        )

    ax2.set_xscale("log")
    ax2.set_xlim(11.0, 9200.0)
    ax2.set_ylim(0.55, 6.0)
    ax2.set_xlabel(r"Spectral Resolving Power $R = \tilde{\nu} / \Delta\tilde{\nu} = \lambda / \Delta\lambda$ (at $700\;\mathrm{cm^{-1}}$)")
    ax2.set_ylabel("Effective Tropospheric Vertical Temp. Resolution (km)")
    ax2.set_title("(b) Spectral Resolving Power vs. Vertical Slicing Capability", fontweight="bold", pad=10)
    ax2.grid(True, which="major", ls=":", lw=0.6, color="#bbbbbb", alpha=0.8)

    legend_handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#d95f02", markeredgecolor="#4d2200", markersize=7.5, label="GEO Broadband Imager"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#386cb0", markeredgecolor="#0b2545", markersize=7.5, label="GEO Filter-Wheel Sounder"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1b9e77", markeredgecolor="#083d2e", markersize=8.0, label="GEO Hyperspectral FTS (Op./Flight)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#66c2a5", markeredgecolor="#083d2e", markersize=8.0, label="GEO Hyperspectral FTS (*Prelim. Target)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#7570b3", markeredgecolor="#2a245c", markersize=8.0, label="LEO Hyperspectral GSICS Reference"),
    ]
    ax2.legend(
        handles=legend_handles, loc="upper right", frameon=True, framealpha=0.94,
        edgecolor="#cccccc", fontsize=7.5, borderpad=0.45,
    )

    fig.suptitle(
        "Geostationary Infrared Sounding Physics: Weighting Functions & the Hyperspectral FTS Leap",
        fontsize=13, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.015,
        "Note: Panel (a) shows idealized clear-sky nadir weighting functions in the U.S. Standard Atmosphere.\n"
        "Panel (b) plots unapodized spectral resolving power at 700 cm⁻¹ (14.3 µm); *Himawari-10 GHMS (FY2030) and GeoXO GXS (2032+) are preliminary target baselines as of 2026.",
        ha="center", fontsize=7.8, color="#444444",
    )

    fig.savefig(output_path, dpi=220)
    plt.close(fig)
    return output_path


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Chapter 7 sounding weighting-function figure")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("figures/fig07_sounding_weighting_functions.png"),
        help="Output PNG path",
    )
    args = parser.parse_args()

    out = plot_sounding_weighting_functions(args.output)
    pressures = np.geomspace(10.0, P0_HPA, 600)
    tau_137 = (P0_HPA / 520.0) ** 2.0
    m_narrow = weighting_function_fwhm_km(
        pressures, weighting_function_lnp(pressures, tau_137, 2.0)
    )
    m_broad = weighting_function_fwhm_km(
        pressures, band_averaged_weighting_function(pressures, tau_137, 2.0, 0.75)
    )
    fts_08 = fts_spectral_resolution_cm1(0.8, "boxcar")
    print(f"Saved {out}")
    print(
        f"13.7 um narrowband peak={m_narrow['peak_pressure_hpa']:.1f} hPa "
        f"({m_narrow['peak_altitude_km']:.2f} km), FWHM={m_narrow['fwhm_km']:.2f} km "
        f"vs. broadband FWHM={m_broad['fwhm_km']:.2f} km"
    )
    print(
        f"FTS OPD=0.8 cm -> sampling={fts_08['sampling_cm1']:.3f} cm^-1, "
        f"boxcar FWHM={fts_08['fwhm_cm1']:.4f} cm^-1, R(700 cm^-1)={spectral_resolving_power(700.0, fts_08['sampling_cm1']):.0f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
