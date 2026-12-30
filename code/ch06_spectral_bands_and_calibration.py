#!/usr/bin/env python3
"""Reproducible optical, detector, spectral-band, and calibration analysis for Chapter 6.

Generates:
  - figures/fig06_geo_imager_spectral_bands.png

Provides offline-reproducible physical models and spectral catalogs covering:
  1. Aperture diffraction limits (Rayleigh criterion) and ground-spot sizes from GEO.
  2. Instantaneous Geometric Field of View (IGFOV), nadir Ground Sample Distance (GSD),
     and off-nadir foreshortening geometry across the geostationary disk.
  3. Circular-aperture optical Modulation Transfer Function (MTF) and square-pixel
     system MTF at detector Nyquist spatial frequency.
  4. Semiconductor bandgap cutoff physics (Si, InGaAs, InSb, and Hansen-Schmit-Casselman
     1982 Hg_{1-x}Cd_xTe alloy bandgap model).
  5. Planck spectral radiance, exact temperature derivative dB/dT, Noise-Equivalent
     Differential Temperature (NEΔT), and ADC quantization temperature step.
  6. Two-point + quadratic blackbody IR calibration and SI-traceable RSS radiometric
     uncertainty budgets.
  7. Multi-fleet spectral band catalog across eight operational GEO optical imagers
     (ABI, AHI, AMI, FCI, AGRI, SEVIRI, INSAT-3D Imager, and MSU-GS).
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np

# Physical constants (SI 2019 exact definitions)
H_PLANCK = 6.62607015e-34      # Planck constant (J s)
C_LIGHT = 2.99792458e8         # Speed of light in vacuum (m s^-1)
K_BOLTZMANN = 1.380649e-23     # Boltzmann constant (J K^-1)
E_CHARGE = 1.602176634e-19     # Elementary charge (C)

# Geostationary reference geometry
R_EARTH_KM = 6378.137          # Equatorial Earth radius (km)
H_GEO_KM = 35786.0             # Nominal GEO altitude above equator (km)
R_GEO_KM = R_EARTH_KM + H_GEO_KM


# ---------------------------------------------------------------------------
# 1. Optical Diffraction, IGFOV / GSD, and MTF Functions
# ---------------------------------------------------------------------------

def diffraction_limit_urad(wavelength_um: float, aperture_m: float) -> float:
    """Return Rayleigh diffraction first-zero angular radius (1.22 * lambda / D) in microradians."""
    if wavelength_um <= 0.0 or aperture_m <= 0.0:
        raise ValueError("wavelength_um and aperture_m must be strictly positive")
    return 1.22 * (wavelength_um * 1e-6 / aperture_m) * 1e6


def diffraction_ground_footprint_km(
    wavelength_um: float,
    aperture_m: float,
    altitude_km: float = H_GEO_KM,
) -> float:
    """Return nadir Rayleigh diffraction ground-spot radius (km) from geostationary altitude."""
    theta_rad = diffraction_limit_urad(wavelength_um, aperture_m) * 1e-6
    return theta_rad * altitude_km


def igfov_and_gsd_km(
    detector_pitch_um: float,
    focal_length_m: float,
    altitude_km: float = H_GEO_KM,
    nadir_angle_deg: float = 0.0,
) -> dict[str, float]:
    """Compute IGFOV (urad), nadir GSD (km), and off-nadir slant range / footprint stretch.

    Parameters
    ----------
    detector_pitch_um : float
        Detector element width/pitch on the focal plane (micrometers).
    focal_length_m : float
        Effective optical focal length (meters).
    altitude_km : float
        Satellite altitude above equatorial Earth surface (km).
    nadir_angle_deg : float
        Off-nadir viewing angle from satellite boresight (degrees; max ~8.69 deg at GEO limb).
    """
    if detector_pitch_um <= 0.0 or focal_length_m <= 0.0 or altitude_km <= 0.0:
        raise ValueError("detector_pitch_um, focal_length_m, and altitude_km must be positive")
    r_sat = R_EARTH_KM + altitude_km
    alpha = math.radians(abs(nadir_angle_deg))
    sin_limb = R_EARTH_KM / r_sat
    if math.sin(alpha) >= sin_limb:
        raise ValueError("nadir_angle_deg points off Earth's disk beyond the limb")

    igfov_rad = (detector_pitch_um * 1e-6) / focal_length_m
    gsd_nadir = igfov_rad * altitude_km

    # Spherical Earth intersection for slant range s and local view zenith angle zeta
    sin_zeta = (r_sat / R_EARTH_KM) * math.sin(alpha)
    zeta = math.asin(sin_zeta)
    central_angle = zeta - alpha
    slant_range = (
        altitude_km
        if alpha == 0.0
        else R_EARTH_KM * math.sin(central_angle) / math.sin(alpha)
    )
    cos_zeta = math.cos(zeta)
    gsd_cross = igfov_rad * slant_range
    gsd_radial = gsd_cross / cos_zeta

    return {
        "igfov_urad": igfov_rad * 1e6,
        "gsd_nadir_km": gsd_nadir,
        "slant_range_km": slant_range,
        "view_zenith_deg": math.degrees(zeta),
        "gsd_cross_km": gsd_cross,
        "gsd_radial_km": gsd_radial,
        "area_stretch_factor": (gsd_cross * gsd_radial) / (gsd_nadir ** 2),
    }


def diffraction_mtf(spatial_freq_norm: float | np.ndarray) -> float | np.ndarray:
    """Incoherent diffraction-limited optical MTF for a circular unobstructed aperture.

    spatial_freq_norm = f / f_cutoff where f_cutoff = D / lambda (cycles rad^-1).
    """
    nu = np.asarray(spatial_freq_norm, dtype=float)
    nu_clipped = np.clip(nu, 0.0, 1.0)
    mtf = (2.0 / np.pi) * (np.arccos(nu_clipped) - nu_clipped * np.sqrt(1.0 - nu_clipped ** 2))
    mtf = np.where((nu >= 0.0) & (nu <= 1.0), mtf, 0.0)
    return float(mtf) if np.ndim(spatial_freq_norm) == 0 else mtf


def system_mtf_at_nyquist(
    wavelength_um: float,
    aperture_m: float,
    gsd_km: float,
    altitude_km: float = H_GEO_KM,
    fill_factor: float = 1.0,
) -> dict[str, float]:
    """Compute optical, detector, and combined system MTF at detector Nyquist frequency."""
    if gsd_km <= 0.0 or not (0.0 < fill_factor <= 1.0):
        raise ValueError("gsd_km must be positive and fill_factor in (0, 1]")
    ifov_rad = gsd_km / altitude_km
    f_nyq = 1.0 / (2.0 * ifov_rad)  # cycles per radian
    f_cutoff = aperture_m / (wavelength_um * 1e-6)  # cycles per radian
    nu_nyq = f_nyq / f_cutoff
    mtf_opt = float(diffraction_mtf(nu_nyq))
    # Square pixel aperture MTF: sinc(fill_factor * f_nyq * ifov) = sin(pi*x)/(pi*x)
    x = 0.5 * fill_factor
    mtf_det = math.sin(math.pi * x) / (math.pi * x)
    return {
        "nu_nyquist": nu_nyq,
        "mtf_optics": mtf_opt,
        "mtf_detector": mtf_det,
        "mtf_system": mtf_opt * mtf_det,
    }


# ---------------------------------------------------------------------------
# 2. Semiconductor Bandgap & Detector Cutoff Physics
# ---------------------------------------------------------------------------

def semiconductor_cutoff_wavelength_um(bandgap_ev: float) -> float:
    """Return long-wavelength photoresponse cutoff lambda_c = hc / (e * E_g) in micrometers."""
    if bandgap_ev <= 0.0:
        raise ValueError("bandgap_ev must be strictly positive")
    return (H_PLANCK * C_LIGHT / (E_CHARGE * bandgap_ev)) * 1e6


def hgcdte_bandgap_ev(x_cd: float, temp_k: float = 60.0) -> float:
    """Hansen, Schmit & Casselman (1982) empirical bandgap (eV) for Hg_{1-x}Cd_xTe."""
    if not (0.15 <= x_cd <= 1.0):
        raise ValueError("x_cd must lie in [0.15, 1.0] for semiconducting HgCdTe")
    if temp_k < 4.0 or temp_k > 350.0:
        raise ValueError("temp_k must lie in [4, 350] K")
    return (
        -0.302
        + 1.93 * x_cd
        - 0.81 * (x_cd ** 2)
        + 0.832 * (x_cd ** 3)
        + 5.35e-4 * temp_k * (1.0 - 2.0 * x_cd)
    )


def hgcdte_cutoff_um(x_cd: float, temp_k: float = 60.0) -> float:
    """Return cutoff wavelength (um) for Hg_{1-x}Cd_xTe at Cd mole fraction x_cd and temperature temp_k."""
    eg = hgcdte_bandgap_ev(x_cd, temp_k)
    if eg <= 0.0:
        raise ValueError("Alloy composition is semimetallic (E_g <= 0)")
    return semiconductor_cutoff_wavelength_um(eg)


# ---------------------------------------------------------------------------
# 3. Planck Radiometry, NEΔT, Quantization, and Calibration Uncertainty
# ---------------------------------------------------------------------------

def planck_radiance_w_m2_sr_um(wavelength_um: float, temp_k: float) -> float:
    """Planck spectral radiance B_lambda(T) in W m^-2 sr^-1 um^-1."""
    if wavelength_um <= 0.0 or temp_k <= 0.0:
        raise ValueError("wavelength_um and temp_k must be strictly positive")
    lam_m = wavelength_um * 1e-6
    c1 = 2.0 * H_PLANCK * (C_LIGHT ** 2)
    c2 = H_PLANCK * C_LIGHT / K_BOLTZMANN
    exponent = c2 / (lam_m * temp_k)
    if exponent > 700.0:
        return 0.0
    b_per_m = (c1 / (lam_m ** 5)) / math.expm1(exponent)
    return b_per_m * 1e-6  # convert per-meter to per-micrometer


def planck_dL_dT(wavelength_um: float, temp_k: float) -> float:
    """Analytical temperature derivative dB_lambda/dT in W m^-2 sr^-1 um^-1 K^-1."""
    if wavelength_um <= 0.0 or temp_k <= 0.0:
        raise ValueError("wavelength_um and temp_k must be strictly positive")
    lam_m = wavelength_um * 1e-6
    c2 = H_PLANCK * C_LIGHT / K_BOLTZMANN
    x = c2 / (lam_m * temp_k)
    if x > 700.0:
        return 0.0
    b_val = planck_radiance_w_m2_sr_um(wavelength_um, temp_k)
    return b_val * (x / temp_k) * (math.exp(x) / math.expm1(x))


def brightness_temperature_k(wavelength_um: float, radiance_w_m2_sr_um: float) -> float:
    """Invert Planck function to brightness temperature (K) from radiance in W m^-2 sr^-1 um^-1."""
    if wavelength_um <= 0.0 or radiance_w_m2_sr_um <= 0.0:
        raise ValueError("wavelength_um and radiance must be strictly positive")
    lam_m = wavelength_um * 1e-6
    c1 = 2.0 * H_PLANCK * (C_LIGHT ** 2)
    c2 = H_PLANCK * C_LIGHT / K_BOLTZMANN
    b_per_m = radiance_w_m2_sr_um * 1e6
    return c2 / (lam_m * math.log1p(c1 / ((lam_m ** 5) * b_per_m)))


def nedt_kelvin(
    wavelength_um: float,
    scene_temp_k: float,
    ner_w_m2_sr_um: float,
) -> float:
    """Compute Noise-Equivalent Differential Temperature NEΔT = NER / (dB/dT) in Kelvin."""
    if ner_w_m2_sr_um < 0.0:
        raise ValueError("ner_w_m2_sr_um must be non-negative")
    dldt = planck_dL_dT(wavelength_um, scene_temp_k)
    if dldt <= 0.0:
        return float("inf")
    return ner_w_m2_sr_um / dldt


def quantization_step_kelvin(
    wavelength_um: float,
    scene_temp_k: float,
    bit_depth: int,
    max_temp_k: float = 400.0,
) -> float:
    """Compute linear-radiance ADC quantization step Delta_T_q (K) at scene_temp_k."""
    if bit_depth < 1:
        raise ValueError("bit_depth must be >= 1")
    l_max = planck_radiance_w_m2_sr_um(wavelength_um, max_temp_k)
    delta_l = l_max / (2 ** bit_depth - 1)
    return nedt_kelvin(wavelength_um, scene_temp_k, delta_l)


def blackbody_calibration_radiance(
    dn_scene: float,
    dn_space: float,
    dn_ict: float,
    ict_temp_k: float,
    wavelength_um: float,
    emissivity: float = 0.995,
    bg_temp_k: float = 290.0,
    quad_coeff: float = 0.0,
) -> float:
    """Two-point + quadratic infrared calibration from space-clamp and ICT blackbody counts."""
    if not (0.0 < emissivity <= 1.0):
        raise ValueError("emissivity must be in (0, 1]")
    delta_ict = dn_ict - dn_space
    if delta_ict == 0.0:
        raise ValueError("dn_ict and dn_space must be distinct")
    l_ict_eff = (
        emissivity * planck_radiance_w_m2_sr_um(wavelength_um, ict_temp_k)
        + (1.0 - emissivity) * planck_radiance_w_m2_sr_um(wavelength_um, bg_temp_k)
    )
    slope_m = (l_ict_eff - quad_coeff * (delta_ict ** 2)) / delta_ict
    delta_scene = dn_scene - dn_space
    return slope_m * delta_scene + quad_coeff * (delta_scene ** 2)


def calibration_uncertainty_budget_k(
    wavelength_um: float,
    scene_temp_k: float = 300.0,
    ict_temp_k: float = 300.0,
    ict_temp_err_k: float = 0.05,
    emissivity: float = 0.995,
    emissivity_err: float = 0.002,
    bg_temp_k: float = 280.0,
    nedt_k: float = 0.05,
    nonlinearity_err_k: float = 0.04,
    stray_light_err_k: float = 0.03,
    srf_shift_um: float = 0.003,
) -> dict[str, float]:
    """Compute SI-traceable RSS infrared radiometric uncertainty budget (1-sigma, Kelvin)."""
    dldt_scene = planck_dL_dT(wavelength_um, scene_temp_k)
    dldt_ict = planck_dL_dT(wavelength_um, ict_temp_k)
    l_scene = planck_radiance_w_m2_sr_um(wavelength_um, scene_temp_k)
    l_ict = planck_radiance_w_m2_sr_um(wavelength_um, ict_temp_k)
    l_bg = planck_radiance_w_m2_sr_um(wavelength_um, bg_temp_k)

    # 1. PRT / ICT thermometry error propagated to scene brightness temperature
    ratio = l_scene / l_ict if l_ict > 0 else 1.0
    u_ict_temp = abs((emissivity * dldt_ict * ict_temp_err_k) * ratio / dldt_scene)

    # 2. ICT emissivity uncertainty interacting with cavity background contrast
    dl_eps = abs(l_ict - l_bg) * emissivity_err * ratio
    u_emissivity = dl_eps / dldt_scene

    # 3. Spectral Response Function (SRF) center-wavelength knowledge uncertainty
    # Estimate dT_b / d(lambda) by finite difference of Planck radiance ratio
    l_shift = planck_radiance_w_m2_sr_um(wavelength_um + srf_shift_um, scene_temp_k)
    tb_shift = brightness_temperature_k(wavelength_um, l_shift)
    # Approximate spectral slope impact under 10% atmosphere/surface contrast
    u_srf = 0.02 * abs(tb_shift - scene_temp_k)

    components = {
        "u_ict_temp_k": u_ict_temp,
        "u_emissivity_k": u_emissivity,
        "u_nedt_k": abs(nedt_k),
        "u_nonlinearity_k": abs(nonlinearity_err_k),
        "u_stray_light_k": abs(stray_light_err_k),
        "u_srf_k": u_srf,
    }
    rss_1sigma = math.sqrt(sum(v ** 2 for v in components.values()))
    components["rss_1sigma_k"] = rss_1sigma
    components["expanded_k2_k"] = 2.0 * rss_1sigma
    return components


# ---------------------------------------------------------------------------
# 4. Multi-Fleet Geostationary Imager Spectral Band Catalog (8 Operational Sensors)
# ---------------------------------------------------------------------------
# Tuple format per band: (band_name, center_um, lam_min_um, lam_max_um, gsd_km, note)
# All wavelengths and GSDs anchored to primary agency documentation & peer-reviewed papers.

GEO_IMAGER_SPECTRAL_BANDS: dict[str, dict[str, Any]] = {
    "ABI": {
        "label": "ABI\n(GOES-16–19, 16 ch)",
        "agency": "NOAA / NASA",
        "aperture_cm": 28.0,
        "full_disk_min": 10.0,
        "bands": [
            ("B01", 0.47, 0.45, 0.49, 1.0, "Blue"),
            ("B02", 0.64, 0.59, 0.69, 0.5, "Red"),
            ("B03", 0.86, 0.846, 0.885, 1.0, "Veggie"),
            ("B04", 1.37, 1.371, 1.386, 2.0, "Cirrus"),
            ("B05", 1.61, 1.58, 1.64, 1.0, "Snow/Ice"),
            ("B06", 2.25, 2.225, 2.275, 2.0, "Cloud size"),
            ("B07", 3.90, 3.80, 4.00, 2.0, "SWIR/Fire (14b)"),
            ("B08", 6.19, 5.77, 6.60, 2.0, "Upper WV"),
            ("B09", 6.95, 6.75, 7.15, 2.0, "Mid WV"),
            ("B10", 7.34, 7.24, 7.44, 2.0, "Lower WV"),
            ("B11", 8.50, 8.30, 8.70, 2.0, "Cloud phase"),
            ("B12", 9.61, 9.42, 9.80, 2.0, "Ozone"),
            ("B13", 10.35, 10.10, 10.60, 2.0, "Clean IR"),
            ("B14", 11.20, 10.80, 11.60, 2.0, "IR window"),
            ("B15", 12.30, 11.80, 12.80, 2.0, "Dirty IR"),
            ("B16", 13.30, 13.00, 13.60, 2.0, "CO2"),
        ],
    },
    "AHI": {
        "label": "AHI\n(Himawari-8/9, 16 ch)",
        "agency": "JMA",
        "aperture_cm": 28.0,
        "full_disk_min": 10.0,
        "bands": [
            ("B01", 0.47, 0.445, 0.495, 1.0, "Blue"),
            ("B02", 0.51, 0.500, 0.520, 1.0, "Green"),
            ("B03", 0.64, 0.625, 0.655, 0.5, "Red"),
            ("B04", 0.86, 0.850, 0.870, 1.0, "Veggie"),
            ("B05", 1.61, 1.600, 1.620, 2.0, "Snow/Ice"),
            ("B06", 2.26, 2.250, 2.270, 2.0, "Cloud size"),
            ("B07", 3.85, 3.74, 3.96, 2.0, "SWIR/Fire"),
            ("B08", 6.25, 6.06, 6.43, 2.0, "Upper WV"),
            ("B09", 6.95, 6.89, 7.01, 2.0, "Mid WV"),
            ("B10", 7.35, 7.26, 7.43, 2.0, "Lower WV"),
            ("B11", 8.60, 8.44, 8.76, 2.0, "Cloud phase"),
            ("B12", 9.63, 9.49, 9.77, 2.0, "Ozone"),
            ("B13", 10.41, 10.16, 10.66, 2.0, "Clean IR"),
            ("B14", 11.24, 10.99, 11.49, 2.0, "IR window"),
            ("B15", 12.38, 12.13, 12.63, 2.0, "Dirty IR"),
            ("B16", 13.28, 13.08, 13.48, 2.0, "CO2"),
        ],
    },
    "AMI": {
        "label": "AMI\n(GK-2A, 16 ch)",
        "agency": "KMA / KARI",
        "aperture_cm": 28.0,
        "full_disk_min": 10.0,
        "bands": [
            ("VI004", 0.47, 0.45, 0.49, 1.0, "Blue"),
            ("VI005", 0.51, 0.495, 0.525, 1.0, "Green"),
            ("VI006", 0.64, 0.60, 0.68, 0.5, "Red"),
            ("VI008", 0.86, 0.845, 0.875, 1.0, "Veggie"),
            ("NR013", 1.38, 1.37, 1.39, 2.0, "Cirrus"),
            ("NR016", 1.61, 1.58, 1.64, 2.0, "Snow/Ice"),
            ("SW038", 3.83, 3.73, 3.93, 2.0, "SWIR/Fire"),
            ("WV063", 6.21, 5.80, 6.62, 2.0, "Upper WV"),
            ("WV069", 6.94, 6.74, 7.14, 2.0, "Mid WV"),
            ("WV073", 7.33, 7.23, 7.43, 2.0, "Lower WV"),
            ("IR087", 8.70, 8.50, 8.90, 2.0, "Cloud phase"),
            ("IR096", 9.60, 9.42, 9.78, 2.0, "Ozone"),
            ("IR105", 10.50, 10.25, 10.75, 2.0, "Clean IR"),
            ("IR112", 11.20, 10.80, 11.60, 2.0, "IR window"),
            ("IR123", 12.30, 11.80, 12.80, 2.0, "Dirty IR"),
            ("IR133", 13.30, 13.00, 13.60, 2.0, "CO2"),
        ],
    },
    "FCI": {
        "label": "FCI\n(MTG-I, 16 ch)",
        "agency": "EUMETSAT / ESA",
        "aperture_cm": 30.0,
        "full_disk_min": 10.0,
        "bands": [
            ("VIS0.4", 0.444, 0.414, 0.474, 1.0, "Blue"),
            ("VIS0.5", 0.510, 0.490, 0.530, 1.0, "Green"),
            ("VIS0.6", 0.640, 0.615, 0.665, 0.5, "Red (HRFI 0.5 km)"),
            ("VIS0.8", 0.865, 0.840, 0.890, 1.0, "NIR"),
            ("VIS0.9", 0.914, 0.904, 0.924, 1.0, "Low WV"),
            ("NIR1.3", 1.380, 1.365, 1.395, 1.0, "Cirrus"),
            ("NIR1.6", 1.610, 1.585, 1.635, 1.0, "Snow/Ice"),
            ("NIR2.2", 2.250, 2.225, 2.275, 0.5, "Cloud size (HRFI 0.5 km)"),
            ("IR3.8", 3.80, 3.60, 4.00, 1.0, "SWIR/Fire (HRFI 1 km)"),
            ("WV6.3", 6.30, 5.80, 6.80, 2.0, "Upper WV"),
            ("WV7.3", 7.35, 7.10, 7.60, 2.0, "Lower WV"),
            ("IR8.7", 8.70, 8.50, 8.90, 2.0, "Cloud phase"),
            ("IR9.7", 9.66, 9.51, 9.81, 2.0, "Ozone"),
            ("IR10.5", 10.50, 10.15, 10.85, 1.0, "Clean IR (HRFI 1 km)"),
            ("IR12.3", 12.30, 12.05, 12.55, 2.0, "Dirty IR"),
            ("IR13.3", 13.30, 13.00, 13.60, 2.0, "CO2"),
        ],
    },
    "AGRI": {
        "label": "AGRI\n(FY-4B, 15 ch)",
        "agency": "CMA / NSMC",
        "aperture_cm": 40.0,
        "full_disk_min": 15.0,
        "bands": [
            ("Ch01", 0.47, 0.45, 0.49, 1.0, "Blue"),
            ("Ch02", 0.65, 0.55, 0.75, 0.5, "Red"),
            ("Ch03", 0.825, 0.75, 0.90, 1.0, "NIR"),
            ("Ch04", 1.379, 1.371, 1.386, 2.0, "Cirrus"),
            ("Ch05", 1.61, 1.58, 1.64, 2.0, "Snow/Ice"),
            ("Ch06", 2.225, 2.10, 2.35, 2.0, "Cloud size"),
            ("Ch07", 3.75, 3.50, 4.00, 2.0, "MWIR High-res"),
            ("Ch08", 3.75, 3.50, 4.00, 4.0, "MWIR Low-res"),
            ("Ch09", 6.25, 5.80, 6.70, 4.0, "Upper WV"),
            ("Ch10", 6.95, 6.75, 7.15, 4.0, "Mid WV"),
            ("Ch11", 7.42, 7.24, 7.60, 4.0, "Lower WV (FY-4B)"),
            ("Ch12", 8.55, 8.30, 8.80, 4.0, "Cloud phase"),
            ("Ch13", 10.80, 10.30, 11.30, 4.0, "IR window"),
            ("Ch14", 12.00, 11.50, 12.50, 4.0, "Dirty IR"),
            ("Ch15", 13.30, 13.00, 13.80, 4.0, "CO2"),
        ],
    },
    "SEVIRI": {
        "label": "SEVIRI\n(MSG, 12 ch)",
        "agency": "EUMETSAT",
        "aperture_cm": 50.0,
        "full_disk_min": 15.0,
        "bands": [
            ("HRV", 0.75, 0.60, 0.90, 1.0, "Broadband VIS"),
            ("VIS0.6", 0.635, 0.56, 0.71, 3.0, "Red"),
            ("VIS0.8", 0.81, 0.74, 0.88, 3.0, "NIR"),
            ("IR1.6", 1.64, 1.50, 1.78, 3.0, "Snow/Ice"),
            ("IR3.9", 3.92, 3.48, 4.36, 3.0, "SWIR/Fire"),
            ("WV6.2", 6.25, 5.35, 7.15, 3.0, "Upper WV"),
            ("WV7.3", 7.35, 6.85, 7.85, 3.0, "Lower WV"),
            ("IR8.7", 8.70, 8.30, 9.10, 3.0, "Cloud phase"),
            ("IR9.7", 9.66, 9.38, 9.94, 3.0, "Ozone"),
            ("IR10.8", 10.80, 9.80, 11.80, 3.0, "IR window"),
            ("IR12.0", 12.00, 11.00, 13.00, 3.0, "Dirty IR"),
            ("IR13.4", 13.40, 12.40, 14.40, 3.0, "CO2"),
        ],
    },
    "INSAT-3D": {
        "label": "INSAT-3D Imager\n(3D/3DR/3DS, 6 ch)",
        "agency": "ISRO / IMD",
        "aperture_cm": 31.0,
        "full_disk_min": 26.0,
        "bands": [
            ("VIS", 0.65, 0.55, 0.75, 1.0, "Visible"),
            ("SWIR", 1.625, 1.55, 1.70, 1.0, "Snow/Ice"),
            ("MIR", 3.90, 3.80, 4.00, 4.0, "MWIR/Fire"),
            ("WV", 6.80, 6.50, 7.10, 8.0, "Water vapor"),
            ("TIR1", 10.80, 10.30, 11.30, 4.0, "IR window"),
            ("TIR2", 12.00, 11.50, 12.50, 4.0, "Split window"),
        ],
    },
    "MSU-GS": {
        "label": "MSU-GS\n(Elektro-L, 10 ch)",
        "agency": "Roshydromet / RKS",
        "aperture_cm": 20.0,
        "full_disk_min": 30.0,
        "bands": [
            ("Ch01", 0.575, 0.50, 0.65, 1.0, "VIS1"),
            ("Ch02", 0.725, 0.65, 0.80, 1.0, "VIS2"),
            ("Ch03", 0.85, 0.80, 0.90, 1.0, "NIR"),
            ("Ch04", 3.75, 3.50, 4.00, 4.0, "MWIR"),
            ("Ch05", 6.35, 5.70, 7.00, 4.0, "Upper WV"),
            ("Ch06", 8.00, 7.50, 8.50, 4.0, "IR 8.0"),
            ("Ch07", 8.70, 8.20, 9.20, 4.0, "IR 8.7"),
            ("Ch08", 9.70, 9.20, 10.20, 4.0, "Ozone"),
            ("Ch09", 10.70, 10.20, 11.20, 4.0, "IR window"),
            ("Ch10", 11.85, 11.20, 12.50, 4.0, "Split window"),
        ],
    },
}


def summarize_imager_catalog() -> dict[str, dict[str, Any]]:
    """Summarize band counts, key spectral capability flags, and finest GSD per imager."""
    summary: dict[str, dict[str, Any]] = {}
    for name, info in GEO_IMAGER_SPECTRAL_BANDS.items():
        bands = info["bands"]
        centers = [b[1] for b in bands]
        solar_gsds = [b[4] for b in bands if b[1] < 3.0]
        ir_gsds = [b[4] for b in bands if b[1] >= 3.0]
        wv_count = sum(1 for c in centers if 5.8 <= c <= 7.6)
        summary[name] = {
            "num_bands": len(bands),
            "has_green_051": any(0.49 <= c <= 0.53 for c in centers),
            "has_cirrus_138": any(1.35 <= c <= 1.41 for c in centers),
            "has_wv_triplet": wv_count >= 3,
            "wv_band_count": wv_count,
            "min_solar_gsd_km": min(solar_gsds),
            "min_ir_gsd_km": min(ir_gsds),
        }
    return summary


# ---------------------------------------------------------------------------
# 5. Publication-Grade Spectral Band & Detector Alignment Figure
# ---------------------------------------------------------------------------

def _gsd_color(gsd_km: float) -> str:
    """Colorblind-safe discrete palette encoding nadir Ground Sample Distance (km)."""
    if gsd_km <= 0.5:
        return "#0B4F6C"   # Deep navy-teal (0.5 km)
    if gsd_km <= 1.0:
        return "#1B998B"   # Teal-emerald (1.0 km)
    if gsd_km <= 2.0:
        return "#F4A261"   # Warm amber (2.0 km)
    if gsd_km <= 3.0:
        return "#E76F51"   # Coral-orange (3.0 km)
    if gsd_km <= 4.0:
        return "#B56576"   # Dusty plum (4.0 km)
    return "#6D597A"       # Deep violet-gray (8.0 km)


def generate_spectral_alignment_figure(out_path: Path) -> Path:
    """Render publication-grade horizontal spectral-band alignment chart (0.4–14.5 um)."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
    })

    imager_order = ["ABI", "AHI", "AMI", "FCI", "AGRI", "SEVIRI", "INSAT-3D", "MSU-GS"]
    n_imagers = len(imager_order)

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1,
        figsize=(14.5, 9.0),
        dpi=300,
        gridspec_kw={"height_ratios": [3.2, 1.3], "hspace": 0.21},
        sharex=True,
    )

    # --- Key feature highlight bands (vertical spans across both panels) ---
    highlights = [
        (0.495, 0.528, "#D8F3DC", "#2D6A4F", "0.51 µm Green\n(AHI/AMI/FCI;\nmissing on ABI)"),
        (1.355, 1.400, "#E0F2FE", "#0369A1", "1.38 µm Cirrus\n(absent on AHI)"),
        (3.60, 4.05, "#FEF3C7", "#B45309", "3.8–3.9 µm\nFire / Fog"),
        (5.75, 7.65, "#EDE9FE", "#5B21B6", "6.2–7.4 µm\nWV Triplet"),
        (10.05, 12.85, "#FFE4E6", "#9F1239", "10.3 / 11.2 / 12.3 µm\nSplit Window"),
    ]
    for xmin, xmax, bg_col, txt_col, label in highlights:
        ax_top.axvspan(xmin, xmax, color=bg_col, alpha=0.58, zorder=0)
        ax_bot.axvspan(xmin, xmax, color=bg_col, alpha=0.32, zorder=0)
        x_mid = math.sqrt(xmin * xmax)
        ax_top.text(
            x_mid, n_imagers - 0.12, label,
            ha="center", va="bottom", fontsize=7.8, fontweight="bold",
            color=txt_col,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=txt_col, alpha=0.92, lw=0.7),
        )

    # --- Plot horizontal band bars for all 8 imagers ---
    bar_h = 0.54
    for idx, key in enumerate(imager_order):
        y = n_imagers - 1 - idx
        info = GEO_IMAGER_SPECTRAL_BANDS[key]

        # Subtle horizontal guide line
        ax_top.axhline(y, color="#CBD5E1", lw=0.6, ls=":", zorder=1)

        # Draw each spectral band
        for bname, center, lmin, lmax, gsd, note in info["bands"]:
            # Visually handle overlapping dual-res or broadband bands cleanly
            y_offset = 0.0
            h = bar_h
            zord = 3
            alpha = 0.92
            edge_col = "#1E293B"
            edge_lw = 0.75
            hatch = None

            if key == "SEVIRI" and bname == "HRV":
                # Broadband HRV spans 0.60–0.90 um; render as lower half strip so VIS0.6/0.8 stay crisp
                y_offset = -0.17
                h = 0.22
                zord = 2
                alpha = 0.85
            elif key == "SEVIRI" and bname in {"VIS0.6", "VIS0.8"}:
                y_offset = 0.11
                h = 0.30
                zord = 4
            elif key == "AGRI" and bname == "Ch07":
                y_offset = 0.13
                h = 0.26
                zord = 4
            elif key == "AGRI" and bname == "Ch08":
                y_offset = -0.14
                h = 0.26
                zord = 3

            # Ensure very narrow SWIR bands (e.g., 1.38 um) remain visually legible in log space
            min_log_w = 0.012
            if math.log10(lmax) - math.log10(lmin) < min_log_w:
                c_log = math.log10(center)
                plot_lmin = 10 ** (c_log - min_log_w / 2.0)
                plot_lmax = 10 ** (c_log + min_log_w / 2.0)
            else:
                plot_lmin, plot_lmax = lmin, lmax

            if key == "FCI" and "HRFI" in note:
                edge_col = "#FACC15"
                edge_lw = 1.45
                hatch = "///"

            rect = mpatches.Rectangle(
                (plot_lmin, y - h / 2.0 + y_offset),
                plot_lmax - plot_lmin,
                h,
                facecolor=_gsd_color(gsd),
                edgecolor=edge_col,
                linewidth=edge_lw,
                hatch=hatch,
                alpha=alpha,
                zorder=zord,
            )
            ax_top.add_patch(rect)

        # Explicitly mark ABI's missing 0.51 um green band with a dashed red box
        if key == "ABI":
            miss_rect = mpatches.Rectangle(
                (0.498, y - bar_h / 2.0),
                0.522 - 0.498,
                bar_h,
                facecolor="none",
                edgecolor="#DC2626",
                linewidth=1.35,
                linestyle="--",
                zorder=5,
            )
            ax_top.add_patch(miss_rect)
            ax_top.text(
                0.510, y, "×", ha="center", va="center",
                fontsize=10.5, fontweight="bold", color="#DC2626", zorder=6,
            )

        # Explicitly mark AHI's omitted 1.38 um cirrus band
        if key == "AHI":
            miss_cir = mpatches.Rectangle(
                (1.362, y - bar_h / 2.0),
                1.396 - 1.362,
                bar_h,
                facecolor="none",
                edgecolor="#0369A1",
                linewidth=1.15,
                linestyle="--",
                zorder=5,
            )
            ax_top.add_patch(miss_cir)
            ax_top.text(
                1.379, y, "×", ha="center", va="center",
                fontsize=9.5, fontweight="bold", color="#0369A1", zorder=6,
            )

        # Mark ABI Band 7 14-bit dynamic range and FCI VIS0.9 low-level WV
        if key == "ABI":
            ax_top.text(
                3.90, y - 0.36, "14-bit", ha="center", va="top",
                fontsize=6.8, fontweight="bold", color="#92400E", zorder=6,
            )
        if key == "FCI":
            ax_top.text(
                0.914, y - 0.35, "0.91", ha="center", va="top",
                fontsize=6.5, fontweight="bold", color="#0F766E", zorder=6,
            )

    ax_top.set_yticks(range(n_imagers))
    ax_top.set_yticklabels(
        [GEO_IMAGER_SPECTRAL_BANDS[k]["label"] for k in reversed(imager_order)],
        fontsize=8.6,
        fontweight="bold",
    )
    ax_top.set_ylim(-0.62, n_imagers + 0.65)
    ax_top.set_title(
        "Global Geostationary Weather Imager Spectral-Band Alignment (0.4–14.5 µm) and Detector/Diffraction Physics",
        fontsize=12.2,
        fontweight="bold",
        pad=12,
        color="#0F172A",
    )

    # Legend for GSD color coding + special markers
    legend_handles = [
        mpatches.Patch(facecolor=_gsd_color(0.5), edgecolor="#1E293B", label="0.5 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(1.0), edgecolor="#1E293B", label="1.0 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(2.0), edgecolor="#1E293B", label="2.0 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(3.0), edgecolor="#1E293B", label="3.0 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(4.0), edgecolor="#1E293B", label="4.0 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(8.0), edgecolor="#1E293B", label="8.0 km GSD"),
        mpatches.Patch(facecolor=_gsd_color(1.0), edgecolor="#FACC15", hatch="///", lw=1.4, label="FCI HRFI (0.5 / 1.0 km)"),
        Line2D([0], [0], marker="x", color="#DC2626", lw=0, markersize=7, markeredgewidth=1.8, label="Omitted band (ABI 0.51 / AHI 1.38 µm)"),
    ]
    ax_top.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.025),
        ncol=4,
        fontsize=7.9,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
    )

    # --- Bottom Panel: Semiconductor Detector Coverage & Rayleigh Diffraction Spot Size ---
    lam_grid = np.geomspace(0.40, 14.5, 400)
    spot_28 = np.array([diffraction_ground_footprint_km(float(w), 0.28) for w in lam_grid])
    spot_50 = np.array([diffraction_ground_footprint_km(float(w), 0.50) for w in lam_grid])

    ax_bot.plot(lam_grid, spot_28, color="#1D4ED8", lw=2.0, label="Rayleigh spot $1.22(\\lambda/D)H_{\\mathrm{GEO}}$, $D=28\\;\\mathrm{cm}$ (ABI/AHI/AMI)")
    ax_bot.plot(lam_grid, spot_50, color="#0F766E", lw=1.8, ls="--", label="Rayleigh spot, $D=50\\;\\mathrm{cm}$ (SEVIRI)")
    ax_bot.axhline(2.0, color="#94A3B8", lw=0.9, ls=":", zorder=1)
    ax_bot.text(0.415, 2.08, "2.0 km nominal IR GSD", fontsize=7.5, color="#475569")
    ax_bot.set_ylabel("Nadir Rayleigh Spot\nRadius (km)", fontsize=8.8, fontweight="bold", color="#1E3A8A")
    ax_bot.set_ylim(0.0, 2.65)
    ax_bot.grid(True, which="major", axis="y", color="#E2E8F0", lw=0.6)

    # Overlay semiconductor bandgap spans cleanly in upper-left / mid region of bottom panel
    detectors = [
        ("Si ($E_g=1.12\\;\\mathrm{eV}$, $\\lambda_c\\approx1.1\\;\\mu\\mathrm{m}$)", 0.40, 1.08, 2.30, "#2563EB"),
        ("InGaAs ($\\lambda_c\\approx1.7\\;\\mu\\mathrm{m}$)", 0.90, 1.72, 1.94, "#0D9488"),
        ("InSb ($\\lambda_c\\approx5.4\\;\\mu\\mathrm{m}$ at 77 K)", 1.00, 5.40, 1.58, "#D97706"),
        ("HgCdTe tunable ($x\\approx0.20$–$0.55$, 60–100 K)", 1.30, 14.50, 1.22, "#9333EA"),
    ]
    for dlabel, dmin, dmax, y_pos, col in detectors:
        ax_bot.plot([dmin, dmax], [y_pos, y_pos], color=col, lw=4.5, solid_capstyle="butt", alpha=0.82, zorder=4)
        # Place label cleanly inside or to the right of short bars
        if dmax < 2.0:
            ax_bot.text(dmax * 1.05, y_pos, dlabel, va="center", ha="left", fontsize=7.4, fontweight="bold", color=col)
        else:
            x_txt = 2.05 if dmax < 10.0 else 5.2
            ax_bot.text(
                x_txt, y_pos + 0.08, dlabel,
                va="bottom", ha="center", fontsize=7.4, fontweight="bold", color=col,
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
            )

    ax_bot.legend(
        loc="center left",
        bbox_to_anchor=(0.005, 0.35),
        fontsize=7.9,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
    )

    # Shared log-scale wavelength axis with rich meteorological ticks
    ax_bot.set_xscale("log")
    ax_bot.set_xlim(0.39, 14.8)
    xticks = [0.4, 0.5, 0.65, 0.85, 1.0, 1.38, 1.61, 2.25, 3.0, 3.9, 5.0, 6.2, 7.3, 8.6, 9.7, 10.8, 12.3, 14.5]
    ax_bot.set_xticks(xticks)
    ax_bot.set_xticklabels([f"{t:g}" for t in xticks], fontsize=8.1)
    ax_bot.xaxis.set_minor_formatter(plt.NullFormatter())
    ax_bot.set_xlabel("Wavelength $\\lambda$ ($\\mu\\mathrm{m}$, logarithmic scale) — Solar Reflective (0.4–2.5 $\\mu\\mathrm{m}$) vs. Mid-Wave & Thermal Infrared (3.5–14.5 $\\mu\\mathrm{m}$)", fontsize=9.4, fontweight="bold")

    # Subtle vertical band divider at 3.0 um (solar vs thermal transition)
    for ax in (ax_top, ax_bot):
        ax.axvline(3.0, color="#64748B", lw=1.0, ls="-.", zorder=2)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.135, right=0.985, top=0.925, bottom=0.075)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def main() -> int:
    parser = argparse.ArgumentParser(description="Chapter 6 GEO imager optical & calibration analysis")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("figures/fig06_geo_imager_spectral_bands.png"),
        help="Output PNG path",
    )
    args = parser.parse_args()

    out = generate_spectral_alignment_figure(args.out)
    print(f"Generated figure: {out}")

    # Print key benchmark metrics for text & unit-test cross-checking
    print("\n--- Diffraction & MTF Benchmarks (GEO H = 35,786 km) ---")
    for label, lam, d_m, gsd in [
        ("ABI 0.64 um (D=28 cm)", 0.64, 0.28, 0.5),
        ("ABI 12.3 um (D=28 cm)", 12.3, 0.28, 2.0),
        ("FCI 10.5 um HRFI (D=30 cm)", 10.5, 0.30, 1.0),
        ("SEVIRI 10.8 um (D=50 cm)", 10.8, 0.50, 3.0),
    ]:
        spot = diffraction_ground_footprint_km(lam, d_m)
        theta = diffraction_limit_urad(lam, d_m)
        mtf = system_mtf_at_nyquist(lam, d_m, gsd)
        print(f"  {label}: theta={theta:.2f} urad, spot={spot:.3f} km, nu_nyq={mtf['nu_nyquist']:.3f}, MTF_sys={mtf['mtf_system']:.3f}")

    print("\n--- Off-Nadir Foreshortening (2.0 km nadir pixel) ---")
    for ang in (0.0, 4.0, 6.0, 7.5, 8.2):
        # 2.0 km nadir => IGFOV = 55.888 urad (e.g., 55.888 um pitch / 1.0 m focal length)
        res = igfov_and_gsd_km(55.888, 1.0, nadir_angle_deg=ang)
        print(
            f"  nadir={ang:.1f} deg -> VZA={res['view_zenith_deg']:.1f} deg, "
            f"slant={res['slant_range_km']:.0f} km, GSD={res['gsd_cross_km']:.2f} x {res['gsd_radial_km']:.2f} km "
            f"(area x{res['area_stretch_factor']:.2f})"
        )

    print("\n--- Semiconductor Bandgap Cutoffs ---")
    print(f"  Si (1.12 eV): lambda_c = {semiconductor_cutoff_wavelength_um(1.12):.3f} um")
    print(f"  InGaAs (0.74 eV): lambda_c = {semiconductor_cutoff_wavelength_um(0.74):.3f} um")
    print(f"  InSb (0.23 eV at 77 K): lambda_c = {semiconductor_cutoff_wavelength_um(0.23):.3f} um")
    for x_cd in (0.30, 0.22, 0.205):
        eg = hgcdte_bandgap_ev(x_cd, 60.0)
        lc = hgcdte_cutoff_um(x_cd, 60.0)
        print(f"  HgCdTe (x={x_cd:.3f}, 60 K): Eg={eg:.4f} eV -> lambda_c={lc:.2f} um")

    print("\n--- NEΔT & Quantization Benchmarks ---")
    for lam, t_k, bits in [(3.9, 300.0, 10), (3.9, 220.0, 10), (3.9, 220.0, 12), (3.9, 220.0, 14), (10.35, 300.0, 12), (10.35, 220.0, 12)]:
        dq = quantization_step_kelvin(lam, t_k, bits, max_temp_k=400.0)
        print(f"  lam={lam:.2f} um, T={t_k:.0f} K, {bits}-bit -> DeltaT_q = {dq:.4f} K")

    # Fixed NER benchmark: NER yielding NEΔT = 0.05 K at 300 K
    for lam in (3.9, 10.35):
        ner_300 = 0.05 * planck_dL_dT(lam, 300.0)
        nedt_220 = nedt_kelvin(lam, 220.0, ner_300)
        print(f"  Fixed NER (0.05 K @ 300 K) at {lam:.2f} um -> NEΔT @ 220 K = {nedt_220:.3f} K")

    print("\n--- Calibration Uncertainty Budget (10.35 um, 300 K) ---")
    bud = calibration_uncertainty_budget_k(10.35, 300.0)
    for k, v in bud.items():
        print(f"  {k}: {v:.4f} K")

    print("\n--- Imager Catalog Summary ---")
    for k, s in summarize_imager_catalog().items():
        print(f"  {k}: {s}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
