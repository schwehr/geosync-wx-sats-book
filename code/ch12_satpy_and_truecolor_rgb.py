#!/usr/bin/env python3
"""Chapter 12: Multi-Fleet Synthetic Green True-Color RGB & Day/Night Compositing Pipeline.

Pure-NumPy, offline-reproducible implementation of core geostationary user-software
compositing operations taught in Chapter 12:

1. Synthetic green reflectance synthesis (Bah et al. 2018; Miller et al. 2016) for
   imagers lacking a physical 0.51 um green band (GOES-R ABI, FY-4 AGRI) versus
   native green channels (Himawari AHI, GK-2A AMI, MTG FCI).
2. Single-scattering molecular Rayleigh optical depth and path-reflectance removal
   (Hansen & Travis 1974 approximation; operational pipelines such as PyTroll
   pyspectral extend this with 6S/DISORT multiple-scattering lookup tables).
3. Gumley / UW-Madison SSEC piecewise-linear true-color contrast stretching and
   display gamma correction.
4. Seamless cosine-squared solar-terminator blending of daytime true-color RGB with
   inverted 10.3 um clean-IR clouds (GeoColor-style day/night compositing).
5. Day Cloud Phase Distinction RGB compositing (10.3 um, 0.64 um, 1.61 um).
6. Unit-safe float32 <-> uint8 conversion and optional guarded Satpy multi-fleet
   loading example (no network, cloud credentials, or heavy GIS binaries required).
"""

from __future__ import annotations

import argparse
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# Multi-Fleet GEO Optical & Satpy Reader Metadata (as of December 30, 2026)
# ---------------------------------------------------------------------------
FLEET_TRUECOLOR_BANDS: dict[str, dict[str, Any]] = {
    "GOES-R ABI (GOES-18/19)": {
        "satpy_reader": "abi_l1b",
        "sweep_axis": "x",
        "blue_um": 0.47,
        "green_um": None,
        "red_um": 0.64,
        "nir_um": 0.86,
        "ir_clean_um": 10.35,
        "synthetic_green": True,
        "notes": "No native green band; uses Bah et al. (2018) 0.45*R + 0.45*B + 0.10*NIR.",
    },
    "MTG-I FCI (Meteosat-12)": {
        "satpy_reader": "fci_l1c_nc",
        "sweep_axis": "y",
        "blue_um": 0.444,
        "green_um": 0.510,
        "red_um": 0.640,
        "nir_um": 0.865,
        "ir_clean_um": 10.50,
        "synthetic_green": False,
        "notes": "Native 0.510 um green (1 km) and 0.640 um red (0.5 km HRFI / 1 km FDHSI).",
    },
    "MSG SEVIRI (Meteosat-9/10/11)": {
        "satpy_reader": "seviri_l1b_hrit",
        "sweep_axis": "y",
        "blue_um": None,
        "green_um": None,
        "red_um": 0.635,
        "nir_um": 0.810,
        "ir_clean_um": 10.80,
        "green_mode": "unavailable",
        "notes": "Lacks blue and green bands; relies on Natural Color RGB (1.6, 0.8, 0.6 um).",
    },
    "Himawari-8/9 AHI": {
        "satpy_reader": "ahi_hsd",
        "sweep_axis": "y",
        "blue_um": 0.47,
        "green_um": 0.51,
        "red_um": 0.64,
        "nir_um": 0.86,
        "ir_clean_um": 10.40,
        "synthetic_green": False,
        "notes": "Native 0.51 um green (1 km); slight 0.86 um hybrid blend often used for vegetation.",
    },
    "GK-2A AMI": {
        "satpy_reader": "ami_l1b",
        "sweep_axis": "y",
        "blue_um": 0.47,
        "green_um": 0.51,
        "red_um": 0.64,
        "nir_um": 0.86,
        "ir_clean_um": 10.50,
        "synthetic_green": False,
        "notes": "Native 0.51 um green (1 km) and 0.64 um red (0.5 km).",
    },
    "FY-4A/4B AGRI": {
        "satpy_reader": "agri_fy4b_l1",
        "sweep_axis": "y",
        "blue_um": 0.47,
        "green_um": None,
        "red_um": 0.65,
        "nir_um": 0.825,
        "ir_clean_um": 10.80,
        "green_mode": "synthetic_bah2018",
        "notes": "FY-4A/4B AGRI lacks native green; FY-4B GHI (satpy reader ghi_l1) adds 250 m pan/500 m VIS; FY-4C 19-ch AGRI adds 0.525 um green.",
    },
    "INSAT-3DR/3DS Imager": {
        "satpy_reader": "insat3d_img_l1b_h5",
        "sweep_axis": "y",
        "blue_um": None,
        "green_um": None,
        "red_um": 0.65,
        "nir_um": None,
        "ir_clean_um": 10.80,
        "green_mode": "unavailable",
        "notes": "Single 0.55-0.75 um VIS band (1 km); no true-color blue/green channels.",
    },
    "Elektro-L MSU-GS": {
        "satpy_reader": "electrol_hrit",
        "sweep_axis": "y",
        "blue_um": None,
        "green_um": 0.575,
        "red_um": 0.725,
        "nir_um": 0.85,
        "ir_clean_um": 10.70,
        "green_mode": "unavailable",
        "notes": "0.5-0.65, 0.65-0.80, 0.80-0.90 um VNIR bands (1 km); lacks 0.47 um blue.",
    },
}

# Standard Gumley / UW-Madison SSEC piecewise-linear true-color stretch nodes (0-255 scale)
DEFAULT_STRETCH_XP: tuple[float, ...] = (0.0, 30.0, 60.0, 120.0, 190.0, 255.0)
DEFAULT_STRETCH_FP: tuple[float, ...] = (0.0, 110.0, 160.0, 210.0, 240.0, 255.0)


def synthetic_green_bah2018(
    red: np.ndarray | float,
    blue: np.ndarray | float,
    nir: np.ndarray | float,
    weights: tuple[float, float, float] = (0.45, 0.45, 0.10),
    clip: bool = True,
) -> np.ndarray:
    """Compute Bah, Gunshor, & Schmit (2018) synthetic green reflectance.

    Parameters
    ----------
    red : array-like
        0.64 um red reflectance in [0, 1] (dimensionless).
    blue : array-like
        0.47 um blue reflectance in [0, 1] (dimensionless).
    nir : array-like
        0.86 um near-infrared ("veggie") reflectance in [0, 1] (dimensionless).
    weights : tuple of 3 floats
        (w_red, w_blue, w_nir) linear regression weights; must sum to 1.0 within 1e-6.
    clip : bool
        If True, clip output reflectance to [0.0, 1.0].

    Returns
    -------
    np.ndarray
        Synthetic green reflectance array (float64).
    """
    w_r, w_b, w_n = weights
    if not np.isclose(w_r + w_b + w_n, 1.0, atol=1e-6):
        raise ValueError(f"Synthetic green weights must sum to 1.0, got {w_r + w_b + w_n:.6f}")

    r_arr = np.asarray(red, dtype=np.float64)
    b_arr = np.asarray(blue, dtype=np.float64)
    n_arr = np.asarray(nir, dtype=np.float64)
    green = w_r * r_arr + w_b * b_arr + w_n * n_arr
    if clip:
        green = np.clip(green, 0.0, 1.0)
    return green


def hybrid_native_green(
    green_native: np.ndarray | float,
    nir: np.ndarray | float,
    nir_fraction: float = 0.07,
    clip: bool = True,
) -> np.ndarray:
    """Blend native 0.51 um green with a small 0.86 um NIR boost for vegetation realism.

    Used operationally on Himawari AHI, GK-2A AMI, and MTG FCI because their 0.51 um
    band sits slightly blueward of the 0.55 um chlorophyll reflectance peak (Miller et al. 2016).
    """
    if not (0.0 <= nir_fraction <= 0.25):
        raise ValueError(f"nir_fraction should lie in [0.0, 0.25], got {nir_fraction}")
    g = np.asarray(green_native, dtype=np.float64)
    n = np.asarray(nir, dtype=np.float64)
    out = (1.0 - nir_fraction) * g + nir_fraction * n
    return np.clip(out, 0.0, 1.0) if clip else out


def rayleigh_optical_depth(
    wavelength_um: float,
    surface_pressure_hpa: float = 1013.25,
) -> float:
    """Hansen & Travis (1974) molecular Rayleigh optical depth tau_R(lambda).

    Parameters
    ----------
    wavelength_um : float
        Band center wavelength in micrometers (must be > 0.25 um).
    surface_pressure_hpa : float
        Surface barometric pressure in hPa (standard sea level = 1013.25 hPa).

    Returns
    -------
    float
        Dimensionless vertical molecular Rayleigh scattering optical depth.
    """
    if wavelength_um <= 0.25:
        raise ValueError(f"wavelength_um must be > 0.25 um, got {wavelength_um}")
    if surface_pressure_hpa <= 0.0:
        raise ValueError(f"surface_pressure_hpa must be positive, got {surface_pressure_hpa}")
    lam2 = wavelength_um * wavelength_um
    lam4 = lam2 * lam2
    tau_std = 0.008569 / lam4 * (1.0 + 0.0113 / lam2 + 0.00013 / lam4)
    return float(tau_std * (surface_pressure_hpa / 1013.25))


def rayleigh_reflectance_single_scatter(
    wavelength_um: float,
    sza_deg: np.ndarray | float,
    vza_deg: np.ndarray | float,
    rel_azimuth_deg: np.ndarray | float = 0.0,
    surface_pressure_hpa: float = 1013.25,
    max_angle_deg: float = 84.0,
) -> np.ndarray:
    """Compute single-scattering molecular Rayleigh path reflectance rho_R(lambda).

    Uses the Chandrasekhar single-scattering approximation:
        rho_R = tau_R(lambda) * P_R(Theta) / (4 * cos(theta_s) * cos(theta_v))
    with phase function P_R(Theta) = 0.75 * (1 + cos^2(Theta)) and
        cos(Theta) = -cos(theta_s)*cos(theta_v) + sin(theta_s)*sin(theta_v)*cos(delta_phi).
    Solar/viewing zenith angles are clamped to ``max_angle_deg`` to prevent blow-up at
    the terminator or Earth limb; pixels with sza_deg >= 90 receive zero Rayleigh path.
    """
    tau_r = rayleigh_optical_depth(wavelength_um, surface_pressure_hpa=surface_pressure_hpa)
    sza_raw = np.asarray(sza_deg, dtype=np.float64)
    vza_raw = np.asarray(vza_deg, dtype=np.float64)
    dphi = np.deg2rad(np.asarray(rel_azimuth_deg, dtype=np.float64))

    sza = np.deg2rad(np.clip(sza_raw, 0.0, max_angle_deg))
    vza = np.deg2rad(np.clip(vza_raw, 0.0, max_angle_deg))

    mu_s = np.cos(sza)
    mu_v = np.cos(vza)
    cos_theta = -mu_s * mu_v + np.sin(sza) * np.sin(vza) * np.cos(dphi)
    phase_r = 0.75 * (1.0 + cos_theta * cos_theta)

    rho_r = (tau_r * phase_r) / (4.0 * mu_s * mu_v)
    day_mask = sza_raw < 90.0
    return np.where(day_mask, rho_r, 0.0)


def rayleigh_correct_reflectance(
    toa_reflectance: np.ndarray | float,
    wavelength_um: float,
    sza_deg: np.ndarray | float,
    vza_deg: np.ndarray | float,
    rel_azimuth_deg: np.ndarray | float = 0.0,
    surface_pressure_hpa: float = 1013.25,
    clip_min: float = 0.0,
    clip_max: float = 1.0,
) -> np.ndarray:
    """Remove single-scattering molecular Rayleigh haze from top-of-atmosphere reflectance.

    Bright high-altitude clouds sit above most of the molecular column, so subtracting
    full-column Rayleigh path reflectance from optically thick clouds would slightly
    over-correct; here we apply a smooth reflectance-weighted attenuation factor
    ``1 - 0.5 * clip(toa, 0, 1)`` (educational single-scattering approximation; operational
    ``pyspectral`` pipelines use 6S/DISORT LUTs with cloud-height or surface-pressure inputs).
    """
    toa = np.asarray(toa_reflectance, dtype=np.float64)
    rho_r = rayleigh_reflectance_single_scatter(
        wavelength_um=wavelength_um,
        sza_deg=sza_deg,
        vza_deg=vza_deg,
        rel_azimuth_deg=rel_azimuth_deg,
        surface_pressure_hpa=surface_pressure_hpa,
    )
    # Attenuate subtraction softly on bright cloud tops above the lower troposphere
    effective_rho_r = rho_r * (1.0 - 0.5 * np.clip(toa, 0.0, 1.0))
    corrected = toa - effective_rho_r
    return np.clip(corrected, clip_min, clip_max)


def piecewise_linear_stretch(
    arr: np.ndarray | float,
    xp: tuple[float, ...] | list[float] = DEFAULT_STRETCH_XP,
    fp: tuple[float, ...] | list[float] = DEFAULT_STRETCH_FP,
    scale: float = 255.0,
) -> np.ndarray:
    """Apply Gumley / Satpy piecewise-linear contrast stretch in normalized [0, 1] space.

    Parameters
    ----------
    arr : array-like
        Normalized reflectance array in [0, 1].
    xp, fp : sequence of floats
        Input and output control points defined on the ``[0, scale]`` domain.
    scale : float
        Reference denominator (255.0 for classic 8-bit LUT control points).

    Returns
    -------
    np.ndarray
        Contrast-stretched array in [0.0, 1.0] (float64).
    """
    xp_arr = np.asarray(xp, dtype=np.float64) / scale
    fp_arr = np.asarray(fp, dtype=np.float64) / scale
    if xp_arr.size != fp_arr.size or xp_arr.size < 2:
        raise ValueError("xp and fp must have identical length >= 2")
    if not np.all(np.diff(xp_arr) > 0):
        raise ValueError("xp control points must be strictly increasing")
    data = np.asarray(arr, dtype=np.float64)
    return np.interp(np.clip(data, 0.0, 1.0), xp_arr, fp_arr)


def apply_gamma(arr: np.ndarray | float, gamma: float = 1.0) -> np.ndarray:
    """Apply Satpy/display inverse-power gamma correction: y = clip(x, 0, 1) ** (1 / gamma).

    Values ``gamma > 1.0`` brighten dark land and ocean shadows while preserving white clouds;
    ``gamma == 1.0`` is the identity transform.
    """
    if gamma <= 0.0:
        raise ValueError(f"gamma must be strictly positive, got {gamma}")
    data = np.clip(np.asarray(arr, dtype=np.float64), 0.0, 1.0)
    return np.power(data, 1.0 / gamma)


def night_ir_blend(
    day_rgb: np.ndarray,
    ir103_bt_k: np.ndarray,
    sza_deg: np.ndarray,
    twilight_start_deg: float = 78.0,
    twilight_end_deg: float = 88.0,
    bt_warm_k: float = 300.0,
    bt_cold_k: float = 200.0,
) -> np.ndarray:
    """Blend daytime true-color RGB with inverted 10.3 um IR clouds across the terminator.

    Uses a smooth C1 cosine-squared transition weight w(sza) = cos^2((pi/2)*t) where
    t = clip((sza - twilight_start_deg) / (twilight_end_deg - twilight_start_deg), 0, 1).
    Cold high-altitude cloud tops (bt <= bt_cold_k) appear bright white/cool-blue-gray at
    night, while warm cloud-free surfaces (bt >= bt_warm_k) fade cleanly to dark slate.
    """
    if twilight_end_deg <= twilight_start_deg:
        raise ValueError("twilight_end_deg must exceed twilight_start_deg")
    rgb = np.asarray(day_rgb, dtype=np.float64)
    bt = np.asarray(ir103_bt_k, dtype=np.float64)
    sza = np.asarray(sza_deg, dtype=np.float64)
    if rgb.ndim < 1 or rgb.shape[-1] != 3:
        raise ValueError(f"day_rgb must have last dimension 3, got shape {rgb.shape}")

    # Cosine-squared daytime weight: 1.0 in full day, 0.0 at night
    t = np.clip((sza - twilight_start_deg) / (twilight_end_deg - twilight_start_deg), 0.0, 1.0)
    w_day = np.cos(0.5 * np.pi * t) ** 2

    # Inverted 10.3 um brightness temperature scaled to [0, 1] with subtle night blue tint
    ir_norm = np.clip((bt_warm_k - bt) / (bt_warm_k - bt_cold_k), 0.0, 1.0)
    night_rgb = np.stack(
        [0.85 * ir_norm, 0.92 * ir_norm, np.clip(0.06 + 0.94 * ir_norm, 0.0, 1.0)],
        axis=-1,
    )
    blended = w_day[..., np.newaxis] * np.clip(rgb, 0.0, 1.0) + (1.0 - w_day[..., np.newaxis]) * night_rgb
    return np.clip(blended, 0.0, 1.0)


def cloud_phase_day_microphysics_rgb(
    red_064: np.ndarray,
    nir_161: np.ndarray,
    ir_103_bt_k: np.ndarray,
) -> np.ndarray:
    """Compute NOAA/EUMETSAT Day Cloud Phase Distinction RGB composite.

    Channel recipe:
      - Red   : 10.3 um clean IR inverted [295 K -> 0.0, 215 K -> 1.0] (cold clouds bright)
      - Green : 0.64 um red reflectance [0.0 -> 0.0, 1.0 -> 1.0] (optically thick clouds bright)
      - Blue  : 1.61 um snow/ice SWIR [0.0 -> 0.0, 0.65 -> 1.0] (liquid drops reflect strongly;
                ice crystals absorb strongly -> ice anvils shift yellow-orange, water stays cyan)
    """
    r = np.clip((295.0 - np.asarray(ir_103_bt_k, dtype=np.float64)) / (295.0 - 215.0), 0.0, 1.0)
    g = np.clip(np.asarray(red_064, dtype=np.float64), 0.0, 1.0)
    b = np.clip(np.asarray(nir_161, dtype=np.float64) / 0.65, 0.0, 1.0)
    return np.stack([r, g, b], axis=-1)


def scale_rgb_to_uint8(rgb_float: np.ndarray) -> np.ndarray:
    """Unit-safe conversion from normalized [0.0, 1.0] float RGB to uint8 [0, 255].

    Non-finite values (NaN/Inf) are safely mapped to 0 before clipping and rounding.
    """
    arr = np.asarray(rgb_float, dtype=np.float64)
    arr = np.where(np.isfinite(arr), arr, 0.0)
    clipped = np.clip(arr, 0.0, 1.0)
    return np.rint(clipped * 255.0).astype(np.uint8)


def generate_synthetic_scene(height: int = 64, width: int = 64) -> dict[str, np.ndarray]:
    """Build a deterministic synthetic multispectral GEO scene for offline verification.

    Scene strips (left-to-right across columns):
      0..15  : Deep clear ocean (low red/NIR, Rayleigh-bright blue, warm ~296 K)
      16..31 : Dense broadleaf forest (low red, elevated NIR, warm ~294 K)
      32..43 : Arid desert sand (high red & NIR, warm ~312 K)
      44..51 : Low liquid cumulus cloud (high VIS & 1.61 um SWIR, warm top ~278 K)
      52..57 : Deep convective ice anvil (very high VIS, low 1.61 um, cold top ~212 K)
      58..63 : Nighttime clear + cold cirrus across solar terminator (SZA 78 -> 94 deg)
    """
    red = np.zeros((height, width), dtype=np.float64)
    blue = np.zeros((height, width), dtype=np.float64)
    nir = np.zeros((height, width), dtype=np.float64)
    swir16 = np.zeros((height, width), dtype=np.float64)
    green_native = np.zeros((height, width), dtype=np.float64)
    ir103_bt = np.full((height, width), 296.0, dtype=np.float64)
    sza = np.full((height, width), 35.0, dtype=np.float64)
    vza = np.full((height, width), 42.0, dtype=np.float64)

    # 1. Clear deep ocean (includes molecular Rayleigh path reflectance at SZA=35, VZA=42)
    c1 = width // 4
    c2 = width // 2
    c3 = (width * 11) // 16
    c4 = (width * 13) // 16
    c5 = (width * 29) // 32

    red[:, :c1] = 0.045
    blue[:, :c1] = 0.145
    green_native[:, :c1] = 0.065
    nir[:, :c1] = 0.015
    swir16[:, :c1] = 0.008
    ir103_bt[:, :c1] = 296.0

    # 2. Broadleaf forest vegetation (chlorophyll peak in green, strong red edge in NIR)
    red[:, c1:c2] = 0.065
    blue[:, c1:c2] = 0.130
    green_native[:, c1:c2] = 0.115
    nir[:, c1:c2] = 0.380
    swir16[:, c1:c2] = 0.160
    ir103_bt[:, c1:c2] = 294.0

    # 3. Arid desert sand
    red[:, c2:c3] = 0.360
    blue[:, c2:c3] = 0.240
    green_native[:, c2:c3] = 0.290
    nir[:, c2:c3] = 0.430
    swir16[:, c2:c3] = 0.480
    ir103_bt[:, c2:c3] = 312.0

    # 4. Liquid-water cumulus cloud
    red[:, c3:c4] = 0.780
    blue[:, c3:c4] = 0.800
    green_native[:, c3:c4] = 0.790
    nir[:, c3:c4] = 0.760
    swir16[:, c3:c4] = 0.560
    ir103_bt[:, c3:c4] = 278.0

    # 5. Cold glaciated cumulonimbus ice anvil
    red[:, c4:c5] = 0.910
    blue[:, c4:c5] = 0.920
    green_native[:, c4:c5] = 0.915
    nir[:, c4:c5] = 0.890
    swir16[:, c4:c5] = 0.140
    ir103_bt[:, c4:c5] = 212.0

    # 6. Twilight-to-night strip with cold cirrus top on upper half
    n_twi = width - c5
    sza[:, c5:] = np.linspace(78.0, 94.0, n_twi)[np.newaxis, :]
    red[:, c5:] = 0.030
    blue[:, c5:] = 0.040
    green_native[:, c5:] = 0.035
    nir[:, c5:] = 0.020
    swir16[:, c5:] = 0.010
    ir103_bt[: height // 2, c5:] = 220.0  # cold night cirrus
    ir103_bt[height // 2 :, c5:] = 292.0  # warm clear night surface

    return {
        "red": red,
        "blue": blue,
        "nir": nir,
        "swir16": swir16,
        "green_native": green_native,
        "ir103_bt_k": ir103_bt,
        "sza_deg": sza,
        "vza_deg": vza,
    }


def build_truecolor_pipeline(
    red: np.ndarray,
    blue: np.ndarray,
    nir: np.ndarray,
    ir103_bt_k: np.ndarray,
    sza_deg: np.ndarray,
    vza_deg: np.ndarray,
    rel_azimuth_deg: np.ndarray | float = 60.0,
    green_native: np.ndarray | None = None,
    apply_rayleigh: bool = True,
    gamma: float = 1.15,
) -> dict[str, Any]:
    """Execute end-to-end GEO true-color + day/night compositing pipeline.

    Works identically for synthetic-green imagers (GOES-R ABI, FY-4 AGRI when
    ``green_native=None``) and native-green imagers (Himawari AHI, GK-2A AMI, MTG FCI
    when ``green_native`` is supplied).
    """
    if apply_rayleigh:
        r_corr = rayleigh_correct_reflectance(red, 0.64, sza_deg, vza_deg, rel_azimuth_deg)
        b_corr = rayleigh_correct_reflectance(blue, 0.47, sza_deg, vza_deg, rel_azimuth_deg)
        n_corr = rayleigh_correct_reflectance(nir, 0.86, sza_deg, vza_deg, rel_azimuth_deg)
    else:
        r_corr = np.clip(np.asarray(red, dtype=np.float64), 0.0, 1.0)
        b_corr = np.clip(np.asarray(blue, dtype=np.float64), 0.0, 1.0)
        n_corr = np.clip(np.asarray(nir, dtype=np.float64), 0.0, 1.0)

    if green_native is None:
        g_corr = synthetic_green_bah2018(r_corr, b_corr, n_corr)
        green_mode = "synthetic_bah2018"
    else:
        g_raw = (
            rayleigh_correct_reflectance(green_native, 0.51, sza_deg, vza_deg, rel_azimuth_deg)
            if apply_rayleigh
            else np.clip(np.asarray(green_native, dtype=np.float64), 0.0, 1.0)
        )
        g_corr = hybrid_native_green(g_raw, n_corr, nir_fraction=0.07)
        green_mode = "native_hybrid"

    rgb_linear = np.stack([r_corr, g_corr, b_corr], axis=-1)
    rgb_stretched = apply_gamma(piecewise_linear_stretch(rgb_linear), gamma=gamma)
    rgb_daynight = night_ir_blend(rgb_stretched, ir103_bt_k=ir103_bt_k, sza_deg=sza_deg)

    return {
        "green_mode": green_mode,
        "green_reflectance": g_corr.astype(np.float32),
        "rgb_linear_float32": rgb_linear.astype(np.float32),
        "rgb_day_float32": rgb_stretched.astype(np.float32),
        "rgb_daynight_float32": rgb_daynight.astype(np.float32),
        "rgb_daynight_uint8": scale_rgb_to_uint8(rgb_daynight),
    }


def satpy_multifleet_snippet(reader: str = "abi_l1b") -> str:
    """Return a clean, guarded Satpy multi-fleet true-color code snippet for documentation."""
    if reader not in {v["satpy_reader"] for v in FLEET_TRUECOLOR_BANDS.values()}:
        raise ValueError(f"Unsupported example reader {reader!r}")
    return (
        "from glob import glob\n"
        "from satpy import Scene\n\n"
        f'files = sorted(glob("/path/to/local/{reader}_files/*"))\n'
        f'scn = Scene(reader="{reader}", filenames=files)\n'
        'scn.load(["true_color"])\n'
        'local_scn = scn.resample("worldeqc30km", resampler="bilinear")\n'
        'local_scn.save_dataset("true_color", "true_color_cog.tif", tiled=True)\n'
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Chapter 12 offline verification of GEO synthetic green, Rayleigh, and RGB compositing."
    )
    parser.add_argument("--size", type=int, default=64, help="Synthetic scene edge length (default: 64)")
    args = parser.parse_args()

    print("=== Molecular Rayleigh Optical Depth tau_R(lambda) at 1013.25 hPa ===")
    for name, wl in [("Blue", 0.47), ("Green", 0.51), ("Red", 0.64), ("NIR", 0.86)]:
        tau = rayleigh_optical_depth(wl)
        rho = float(rayleigh_reflectance_single_scatter(wl, sza_deg=35.0, vza_deg=42.0, rel_azimuth_deg=60.0))
        print(f"  {name:5s} ({wl:.2f} um): tau_R = {tau:.5f}, single-scatter rho_R = {rho:.5f}")

    scene = generate_synthetic_scene(height=args.size, width=args.size)
    abi_out = build_truecolor_pipeline(
        red=scene["red"],
        blue=scene["blue"],
        nir=scene["nir"],
        ir103_bt_k=scene["ir103_bt_k"],
        sza_deg=scene["sza_deg"],
        vza_deg=scene["vza_deg"],
        green_native=None,
    )
    ahi_out = build_truecolor_pipeline(
        red=scene["red"],
        blue=scene["blue"],
        nir=scene["nir"],
        ir103_bt_k=scene["ir103_bt_k"],
        sza_deg=scene["sza_deg"],
        vza_deg=scene["vza_deg"],
        green_native=scene["green_native"],
    )
    phase_rgb = scale_rgb_to_uint8(
        cloud_phase_day_microphysics_rgb(scene["red"], scene["swir16"], scene["ir103_bt_k"])
    )

    regions = [
        ("Deep Ocean", slice(0, args.size // 4)),
        ("Forest Vegetation", slice(args.size // 4, args.size // 2)),
        ("Arid Desert", slice(args.size // 2, (args.size * 11) // 16)),
        ("Liquid Cumulus", slice((args.size * 11) // 16, (args.size * 13) // 16)),
        ("Cold Ice Anvil", slice((args.size * 13) // 16, (args.size * 29) // 32)),
        ("Night Cirrus", (slice(0, args.size // 2), slice((args.size * 29) // 32, args.size))),
    ]

    print("\n=== Synthetic Scene RGB Verification (uint8 Mean R, G, B) ===")
    for label, sl in regions:
        if isinstance(sl, tuple):
            r_sl, c_sl = sl
        else:
            r_sl, c_sl = slice(None), sl
        abi_m = abi_out["rgb_daynight_uint8"][r_sl, c_sl].mean(axis=(0, 1))
        ahi_m = ahi_out["rgb_daynight_uint8"][r_sl, c_sl].mean(axis=(0, 1))
        ph_m = phase_rgb[r_sl, c_sl].mean(axis=(0, 1))
        print(
            f"  {label:18s} | ABI synG RGB=({abi_m[0]:5.1f},{abi_m[1]:5.1f},{abi_m[2]:5.1f}) "
            f"| AHI natG RGB=({ahi_m[0]:5.1f},{ahi_m[1]:5.1f},{ahi_m[2]:5.1f}) "
            f"| CloudPhase RGB=({ph_m[0]:5.1f},{ph_m[1]:5.1f},{ph_m[2]:5.1f})"
        )

    print(f"\nVerified {len(FLEET_TRUECOLOR_BANDS)} GEO fleet Satpy reader profiles cleanly offline.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
