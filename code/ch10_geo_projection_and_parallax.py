#!/usr/bin/env python3
"""Reproducible geolocation, CGMS/GOES-R projection, and cloud parallax models for Chapter 10.

Generates:
  - figures/fig10_geo_projection_and_foreshortening.png
  - figures/fig10_cloud_parallax_geometry.png

Provides offline-reproducible ellipsoidal geodesy, normalized geostationary
projection (+proj=geos), sweep-axis divergence analysis, pixel foreshortening,
and 3-D cloud-top parallax forward/inverse models using only numpy and matplotlib:
  1. WGS84 and GRS80 geodetic <-> geocentric latitude and ECEF conversions.
  2. Exact forward and inverse CGMS LRIT/HRIT Section 4.4 / GOES-R PUG Vol. 3
     ellipsoidal geostationary projection supporting both sweep='x' (GOES-R
     Fixed Grid) and sweep='y' (CGMS default: MSG, MTG, Himawari, FY-4, GK-2A,
     INSAT-3D/3DR/3DS, Elektro-L).
  3. CGMS integer column/row <-> scan-angle conversion via CFAC/LFAC/COFF/LOFF.
  4. Quantitative sweep='x' vs. sweep='y' misconfiguration error calculation.
  5. Exact ellipsoidal viewing zenith/azimuth, slant range, and pixel footprint
     growth (cross-radial, radial, and area magnification factor).
  6. Exact 3-D ellipsoidal ray-intersection cloud-top parallax displacement and
     Newton-refined inverse parallax correction (Bielinski 2020) plus comparison
     against the elevated-ellipsoid approximation (Vicente et al. 2002).
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch
import numpy as np

# ---------------------------------------------------------------------------
# Reference Ellipsoid & Geostationary Orbit Constants (SI units: meters)
# ---------------------------------------------------------------------------
WGS84_A = 6378137.0
WGS84_INV_F = 298.257223563
WGS84_F = 1.0 / WGS84_INV_F
WGS84_B = WGS84_A * (1.0 - WGS84_F)            # 6356752.314245179 m

GRS80_A = 6378137.0
GRS80_INV_F = 298.257222101
GRS80_F = 1.0 / GRS80_INV_F
GRS80_B = GRS80_A * (1.0 - GRS80_F)            # 6356752.314140356 m

GOESR_H = 35786023.0                            # GOES-R PUG perspective_point_height (m)
CGMS_A = 6378169.0                              # CGMS/MSG equatorial radius (m)
CGMS_B = 6356583.8                              # CGMS/MSG polar radius (m)
CGMS_H = 35785831.0                             # CGMS/MSG altitude above equator (m)

# Master operational projection parameters across the seven sovereign GEO fleets
FLEET_PROJECTION_PARAMS: dict[str, dict[str, Any]] = {
    "GOES-East (ABI)": {
        "agency": "NOAA / NASA",
        "lon_0_deg": -75.2,
        "h_m": 35786023.0,
        "a_m": GRS80_A,
        "b_m": 6356752.31414,
        "sweep": "x",
        "ellipsoid": "GRS80",
        "native_coords": "Fixed Grid radians (x, y)",
    },
    "GOES-West (ABI)": {
        "agency": "NOAA / NASA",
        "lon_0_deg": -137.0,
        "h_m": 35786023.0,
        "a_m": GRS80_A,
        "b_m": 6356752.31414,
        "sweep": "x",
        "ellipsoid": "GRS80",
        "native_coords": "Fixed Grid radians (x, y)",
    },
    "MTG-I1 (FCI)": {
        "agency": "EUMETSAT",
        "lon_0_deg": 0.0,
        "h_m": 35786400.0,
        "a_m": WGS84_A,
        "b_m": WGS84_B,
        "sweep": "y",
        "ellipsoid": "WGS84",
        "native_coords": "Fixed Grid radians (x, y; S2N)",
    },
    "MSG (SEVIRI)": {
        "agency": "EUMETSAT",
        "lon_0_deg": 0.0,
        "h_m": CGMS_H,
        "a_m": CGMS_A,
        "b_m": CGMS_B,
        "sweep": "y",
        "ellipsoid": "CGMS/EUMETSAT",
        "native_coords": "CGMS CFAC/LFAC col/row",
    },
    "Himawari-8/9 (AHI)": {
        "agency": "JMA",
        "lon_0_deg": 140.7,
        "h_m": 35785863.0,
        "a_m": WGS84_A,
        "b_m": 6356752.3,
        "sweep": "y",
        "ellipsoid": "WGS84",
        "native_coords": "CGMS CFAC/LFAC col/row (HSD)",
    },
    "FY-4B (AGRI)": {
        "agency": "CMA / NSMC",
        "lon_0_deg": 105.0,
        "h_m": 35785863.0,
        "a_m": WGS84_A,
        "b_m": 6356752.3,
        "sweep": "y",
        "ellipsoid": "WGS84",
        "native_coords": "CGMS CFAC/LFAC col/row (NOM)",
    },
    "GK-2A (AMI)": {
        "agency": "KMA / KARI",
        "lon_0_deg": 128.2,
        "h_m": 35785863.0,
        "a_m": WGS84_A,
        "b_m": WGS84_B,
        "sweep": "y",
        "ellipsoid": "WGS84",
        "native_coords": "CGMS CFAC/LFAC col/row",
    },
    "INSAT-3DS (Imager)": {
        "agency": "ISRO / IMD",
        "lon_0_deg": 82.0,
        "h_m": 35785831.0,
        "a_m": WGS84_A,
        "b_m": WGS84_B,
        "sweep": "y",
        "ellipsoid": "WGS84",
        "native_coords": "L1B GEO / L1C Mercator",
    },
    "Elektro-L N3/N5 (MSU-GS)": {
        "agency": "Roshydromet / Roscosmos",
        "lon_0_deg": 76.0,
        "h_m": CGMS_H,
        "a_m": CGMS_A,
        "b_m": CGMS_B,
        "sweep": "y",
        "ellipsoid": "CGMS/WGS84",
        "native_coords": "CGMS CFAC/LFAC col/row",
    },
}


# ---------------------------------------------------------------------------
# 1. Geodesy Helpers: Ellipsoid Conversions and Geodesic Distance
# ---------------------------------------------------------------------------

def geodetic_to_geocentric_lat(
    lat_deg: float | np.ndarray,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> float | np.ndarray:
    """Convert geodetic latitude (deg) to geocentric latitude (deg) on ellipsoid (a, b)."""
    scalar = np.isscalar(lat_deg)
    phi = np.deg2rad(np.asarray(lat_deg, dtype=float))
    ratio_sq = (b / a) ** 2
    phi_c = np.arctan(ratio_sq * np.tan(phi))
    out = np.rad2deg(phi_c)
    return float(out) if scalar else out


def geocentric_to_geodetic_lat(
    lat_c_deg: float | np.ndarray,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> float | np.ndarray:
    """Convert geocentric latitude (deg) to geodetic latitude (deg) on ellipsoid (a, b)."""
    scalar = np.isscalar(lat_c_deg)
    phi_c = np.deg2rad(np.asarray(lat_c_deg, dtype=float))
    inv_ratio_sq = (a / b) ** 2
    phi = np.arctan(inv_ratio_sq * np.tan(phi_c))
    out = np.rad2deg(phi)
    return float(out) if scalar else out


def geodetic_to_ecef(
    lat_deg: float | np.ndarray,
    lon_deg: float | np.ndarray,
    alt_m: float | np.ndarray = 0.0,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | tuple[float, float, float]:
    """Convert geodetic (lat_deg, lon_deg, alt_m) to ECEF Cartesian (X, Y, Z) in meters."""
    scalar = np.isscalar(lat_deg) and np.isscalar(lon_deg) and np.isscalar(alt_m)
    phi = np.deg2rad(np.asarray(lat_deg, dtype=float))
    lam = np.deg2rad(np.asarray(lon_deg, dtype=float))
    h = np.asarray(alt_m, dtype=float)
    e2 = 1.0 - (b / a) ** 2
    sin_phi = np.sin(phi)
    cos_phi = np.cos(phi)
    n_val = a / np.sqrt(1.0 - e2 * sin_phi * sin_phi)
    x = (n_val + h) * cos_phi * np.cos(lam)
    y = (n_val + h) * cos_phi * np.sin(lam)
    z = (n_val * (1.0 - e2) + h) * sin_phi
    if scalar:
        return float(x), float(y), float(z)
    return x, y, z


def ecef_to_geodetic(
    x_m: float | np.ndarray,
    y_m: float | np.ndarray,
    z_m: float | np.ndarray,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | tuple[float, float, float]:
    """Convert ECEF (X, Y, Z) in meters to geodetic (lat_deg, lon_deg, alt_m)."""
    scalar = np.isscalar(x_m) and np.isscalar(y_m) and np.isscalar(z_m)
    x = np.asarray(x_m, dtype=float)
    y = np.asarray(y_m, dtype=float)
    z = np.asarray(z_m, dtype=float)
    e2 = 1.0 - (b / a) ** 2
    p = np.hypot(x, y)
    lam = np.arctan2(y, x)

    # Bowring initial guess followed by 6 fixed-point iterations (< 1e-13 rad)
    phi = np.arctan2(z, p * (1.0 - e2))
    for _ in range(6):
        sin_phi = np.sin(phi)
        n_val = a / np.sqrt(1.0 - e2 * sin_phi * sin_phi)
        phi = np.arctan2(z + e2 * n_val * sin_phi, p)

    sin_phi = np.sin(phi)
    cos_phi = np.cos(phi)
    n_val = a / np.sqrt(1.0 - e2 * sin_phi * sin_phi)
    safe_cos = np.where(np.abs(cos_phi) > 1e-10, cos_phi, 1.0)
    safe_sin = np.where(np.abs(sin_phi) > 1e-10, sin_phi, 1.0)
    alt = np.where(
        np.abs(cos_phi) > 1e-10,
        p / safe_cos - n_val,
        np.abs(z) / np.abs(safe_sin) - n_val * (1.0 - e2),
    )
    lat_deg = np.rad2deg(phi)
    lon_deg = np.rad2deg(lam)
    if scalar:
        return float(lat_deg), float(lon_deg), float(alt)
    return lat_deg, lon_deg, alt


def geodesic_distance_km(
    lat1_deg: float,
    lon1_deg: float,
    lat2_deg: float,
    lon2_deg: float,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> float:
    """Compute ellipsoidal geodesic distance (km) via Vincenty's inverse formula."""
    if any(math.isnan(v) for v in (lat1_deg, lon1_deg, lat2_deg, lon2_deg)):
        return float("nan")
    f = (a - b) / a
    phi1 = math.radians(lat1_deg)
    phi2 = math.radians(lat2_deg)
    l_diff = math.radians(((lon2_deg - lon1_deg + 180.0) % 360.0) - 180.0)
    if abs(phi1 - phi2) < 1e-14 and abs(l_diff) < 1e-14:
        return 0.0

    u1 = math.atan((1.0 - f) * math.tan(phi1))
    u2 = math.atan((1.0 - f) * math.tan(phi2))
    sin_u1, cos_u1 = math.sin(u1), math.cos(u1)
    sin_u2, cos_u2 = math.sin(u2), math.cos(u2)

    lam = l_diff
    for _ in range(100):
        sin_lam = math.sin(lam)
        cos_lam = math.cos(lam)
        sin_sigma = math.hypot(
            cos_u2 * sin_lam,
            cos_u1 * sin_u2 - sin_u1 * cos_u2 * cos_lam,
        )
        if sin_sigma == 0.0:
            return 0.0
        cos_sigma = sin_u1 * sin_u2 + cos_u1 * cos_u2 * cos_lam
        sigma = math.atan2(sin_sigma, cos_sigma)
        sin_alpha = cos_u1 * cos_u2 * sin_lam / sin_sigma
        cos2_alpha = 1.0 - sin_alpha * sin_alpha
        cos_2sigma_m = (
            0.0 if cos2_alpha == 0.0 else cos_sigma - 2.0 * sin_u1 * sin_u2 / cos2_alpha
        )
        c_val = (f / 16.0) * cos2_alpha * (4.0 + f * (4.0 - 3.0 * cos2_alpha))
        lam_prev = lam
        lam = l_diff + (1.0 - c_val) * f * sin_alpha * (
            sigma
            + c_val
            * sin_sigma
            * (cos_2sigma_m + c_val * cos_sigma * (-1.0 + 2.0 * cos_2sigma_m * cos_2sigma_m))
        )
        if abs(lam - lam_prev) < 1e-12:
            break
    else:
        # Spherical fallback for nearly antipodal pairs
        r_mean = (2.0 * a + b) / 3.0
        dphi = phi2 - phi1
        h = math.sin(dphi / 2.0) ** 2 + math.cos(phi1) * math.cos(phi2) * math.sin(l_diff / 2.0) ** 2
        return 2.0 * r_mean * math.asin(min(1.0, math.sqrt(h))) / 1000.0

    u_sq = cos2_alpha * (a * a - b * b) / (b * b)
    big_a = 1.0 + (u_sq / 16384.0) * (4096.0 + u_sq * (-768.0 + u_sq * (320.0 - 175.0 * u_sq)))
    big_b = (u_sq / 1024.0) * (256.0 + u_sq * (-128.0 + u_sq * (74.0 - 47.0 * u_sq)))
    delta_sigma = (
        big_b
        * sin_sigma
        * (
            cos_2sigma_m
            + (big_b / 4.0)
            * (
                cos_sigma * (-1.0 + 2.0 * cos_2sigma_m * cos_2sigma_m)
                - (big_b / 6.0)
                * cos_2sigma_m
                * (-3.0 + 4.0 * sin_sigma * sin_sigma)
                * (-3.0 + 4.0 * cos_2sigma_m * cos_2sigma_m)
            )
        )
    )
    return (b * big_a * (sigma - delta_sigma)) / 1000.0


# ---------------------------------------------------------------------------
# 2. Exact Normalized Geostationary Projection (+proj=geos, sweep='x'|'y')
# ---------------------------------------------------------------------------

def geo_forward(
    lat_deg: float | np.ndarray,
    lon_deg: float | np.ndarray,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = GRS80_A,
    b: float = GRS80_B,
    sweep: str = "x",
) -> tuple[float, float] | tuple[np.ndarray, np.ndarray]:
    """Forward ellipsoidal normalized geostationary projection: (lat, lon) -> (x_rad, y_rad).

    Matches PROJ ``+proj=geos`` (``geos.cpp``), GOES-R PUG Vol. 3 Section 5.1.2.8
    (when ``sweep='x'``), and CGMS LRIT/HRIT Section 4.4.3.2 (when ``sweep='y'``).
    Points beyond Earth's visible horizon return ``(nan, nan)``.

    Parameters
    ----------
    lat_deg, lon_deg : float or np.ndarray
        Geodetic latitude and longitude in degrees (North/East positive).
    lon_0_deg : float
        Sub-satellite longitude in degrees East (e.g., -75.2 for GOES-East).
    h_m : float
        Perspective point height above the equatorial ellipsoid surface (meters).
    a, b : float
        Reference ellipsoid semi-major and semi-minor axes (meters).
    sweep : {'x', 'y'}
        Scanning sweep angle axis ('x' for GOES-R ABI/GLM; 'y' for CGMS default
        including MSG, MTG, Himawari-8/9, FY-4, GK-2A, INSAT-3D/3DR/3DS, Elektro-L).

    Returns
    -------
    (x_rad, y_rad)
        Geostationary fixed-grid viewing angles in radians (x positive East,
        y positive North). Multiply by ``h_m`` to obtain PROJ meters.
    """
    if sweep not in {"x", "y"}:
        raise ValueError(f"sweep must be 'x' or 'y', got {sweep!r}")
    if h_m <= 0.0 or a <= 0.0 or b <= 0.0:
        raise ValueError("h_m, a, and b must be strictly positive")

    scalar = np.isscalar(lat_deg) and np.isscalar(lon_deg)
    phi = np.deg2rad(np.asarray(lat_deg, dtype=float))
    dlam = np.deg2rad(((np.asarray(lon_deg, dtype=float) - lon_0_deg + 180.0) % 360.0) - 180.0)

    e2 = 1.0 - (b / a) ** 2
    a2_over_b2 = (a / b) ** 2
    H = a + h_m

    # Geocentric latitude and ellipsoidal radius
    phi_c = np.arctan((1.0 - e2) * np.tan(phi))
    cos_phic = np.cos(phi_c)
    sin_phic = np.sin(phi_c)
    r_c = b / np.sqrt(1.0 - e2 * cos_phic * cos_phic)

    # Surface coordinates in sub-satellite-aligned ECEF frame
    vx = r_c * cos_phic * np.cos(dlam)
    vy = r_c * cos_phic * np.sin(dlam)
    vz = r_c * sin_phic

    # Exact ellipsoidal horizon visibility test: n . (S - P) >= 0
    sx = H - vx
    visible = (sx * vx - vy * vy - a2_over_b2 * vz * vz) >= 0.0

    if sweep == "x":
        x_rad = np.arctan2(vy, np.hypot(sx, vz))
        y_rad = np.arctan2(vz, sx)
    else:
        x_rad = np.arctan2(vy, sx)
        y_rad = np.arctan2(vz, np.hypot(sx, vy))

    x_out = np.where(visible, x_rad, np.nan)
    y_out = np.where(visible, y_rad, np.nan)
    if scalar:
        return float(x_out), float(y_out)
    return x_out, y_out


def geo_inverse(
    x_rad: float | np.ndarray,
    y_rad: float | np.ndarray,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = GRS80_A,
    b: float = GRS80_B,
    sweep: str = "x",
) -> tuple[float, float] | tuple[np.ndarray, np.ndarray]:
    """Inverse ellipsoidal normalized geostationary projection: (x_rad, y_rad) -> (lat, lon).

    Off-Earth viewing rays (negative quadratic discriminant) return ``(nan, nan)``.
    """
    if sweep not in {"x", "y"}:
        raise ValueError(f"sweep must be 'x' or 'y', got {sweep!r}")
    if h_m <= 0.0 or a <= 0.0 or b <= 0.0:
        raise ValueError("h_m, a, and b must be strictly positive")

    scalar = np.isscalar(x_rad) and np.isscalar(y_rad)
    x = np.asarray(x_rad, dtype=float)
    y = np.asarray(y_rad, dtype=float)

    H = a + h_m
    a2_over_b2 = (a / b) ** 2

    cos_x, sin_x = np.cos(x), np.sin(x)
    cos_y, sin_y = np.cos(y), np.sin(y)

    # Unit viewing ray from satellite (H, 0, 0) toward Earth
    ux = -cos_x * cos_y
    if sweep == "x":
        uy = sin_x
        uz = cos_x * sin_y
    else:
        uy = sin_x * cos_y
        uz = sin_y

    # Quadratic ray-ellipsoid intersection: A*s^2 + B*s + C = 0
    qa = ux * ux + uy * uy + a2_over_b2 * uz * uz
    qb = 2.0 * H * ux
    qc = H * H - a * a
    disc = qb * qb - 4.0 * qa * qc
    valid = (disc >= 0.0) & (ux < 0.0)

    safe_disc = np.where(valid, disc, 0.0)
    s = (-qb - np.sqrt(safe_disc)) / (2.0 * qa)

    vx = H + s * ux
    vy = s * uy
    vz = s * uz

    lam = np.deg2rad(lon_0_deg) + np.arctan2(vy, vx)
    phi = np.arctan2(a2_over_b2 * vz, np.hypot(vx, vy))

    # Wrap longitude into [-180, 180)
    lon_deg = ((np.rad2deg(lam) + 180.0) % 360.0) - 180.0
    lat_deg = np.rad2deg(phi)

    lat_out = np.where(valid, lat_deg, np.nan)
    lon_out = np.where(valid, lon_deg, np.nan)
    if scalar:
        return float(lat_out), float(lon_out)
    return lat_out, lon_out


def cgms_col_row_to_radians(
    col: float | np.ndarray,
    row: float | np.ndarray,
    coff: float,
    loff: float,
    cfac: float,
    lfac: float,
) -> tuple[float, float] | tuple[np.ndarray, np.ndarray]:
    """Convert CGMS LRIT/HRIT integer column/row indices to viewing angles (rad).

    Implements CGMS 03 Section 4.4.4:
        x_deg = (col - COFF) * 2^16 / CFAC
        y_deg = (row - LOFF) * 2^16 / LFAC
    """
    if cfac == 0.0 or lfac == 0.0:
        raise ValueError("cfac and lfac must be non-zero")
    scalar = np.isscalar(col) and np.isscalar(row)
    scale = 65536.0
    x_deg = (np.asarray(col, dtype=float) - coff) * scale / cfac
    y_deg = (np.asarray(row, dtype=float) - loff) * scale / lfac
    x_rad = np.deg2rad(x_deg)
    y_rad = np.deg2rad(y_deg)
    if scalar:
        return float(x_rad), float(y_rad)
    return x_rad, y_rad


def cgms_radians_to_col_row(
    x_rad: float | np.ndarray,
    y_rad: float | np.ndarray,
    coff: float,
    loff: float,
    cfac: float,
    lfac: float,
) -> tuple[float, float] | tuple[np.ndarray, np.ndarray]:
    """Convert viewing angles (rad) to CGMS LRIT/HRIT column/row indices."""
    scalar = np.isscalar(x_rad) and np.isscalar(y_rad)
    scale = 65536.0
    col = coff + np.rad2deg(np.asarray(x_rad, dtype=float)) * cfac / scale
    row = loff + np.rad2deg(np.asarray(y_rad, dtype=float)) * lfac / scale
    if scalar:
        return float(col), float(row)
    return col, row


def sweep_axis_mismatch_km(
    lat_deg: float,
    lon_deg: float,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = GRS80_A,
    b: float = GRS80_B,
) -> dict[str, float]:
    """Quantify geolocation error (km) if sweep='x' angles are inverted with sweep='y'."""
    x_rad, y_rad = geo_forward(lat_deg, lon_deg, lon_0_deg=lon_0_deg, h_m=h_m, a=a, b=b, sweep="x")
    if math.isnan(x_rad) or math.isnan(y_rad):
        return {
            "x_rad": float("nan"),
            "y_rad": float("nan"),
            "wrong_lat_deg": float("nan"),
            "wrong_lon_deg": float("nan"),
            "error_km": float("nan"),
        }
    wrong_lat, wrong_lon = geo_inverse(x_rad, y_rad, lon_0_deg=lon_0_deg, h_m=h_m, a=a, b=b, sweep="y")
    err_km = geodesic_distance_km(lat_deg, lon_deg, wrong_lat, wrong_lon, a=a, b=b)
    return {
        "x_rad": float(x_rad),
        "y_rad": float(y_rad),
        "wrong_lat_deg": float(wrong_lat),
        "wrong_lon_deg": float(wrong_lon),
        "error_km": float(err_km),
    }


# ---------------------------------------------------------------------------
# 3. Ellipsoidal Viewing Geometry & Pixel Footprint Foreshortening
# ---------------------------------------------------------------------------

def viewing_geometry_and_footprint(
    lat_deg: float,
    lon_deg: float,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = WGS84_A,
    b: float = WGS84_B,
    nadir_gsd_km: float = 2.0,
) -> dict[str, float | bool]:
    """Compute exact ellipsoidal viewing zenith/azimuth, slant range, and GSD growth."""
    if nadir_gsd_km <= 0.0:
        raise ValueError("nadir_gsd_km must be positive")
    H = a + h_m
    px, py, pz = geodetic_to_ecef(lat_deg, lon_deg, 0.0, a=a, b=b)
    lam0 = math.radians(lon_0_deg)
    sx_ecef, sy_ecef, sz_ecef = H * math.cos(lam0), H * math.sin(lam0), 0.0

    # Vector from ground target P to satellite S in ECEF
    dx, dy, dz = sx_ecef - px, sy_ecef - py, sz_ecef - pz
    slant_m = math.sqrt(dx * dx + dy * dy + dz * dz)

    # Local East-North-Up (ENU) basis at geodetic (lat, lon)
    phi = math.radians(lat_deg)
    lam = math.radians(lon_deg)
    sin_p, cos_p = math.sin(phi), math.cos(phi)
    sin_l, cos_l = math.sin(lam), math.cos(lam)

    e_comp = -sin_l * dx + cos_l * dy
    n_comp = -sin_p * cos_l * dx - sin_p * sin_l * dy + cos_p * dz
    u_comp = cos_p * cos_l * dx + cos_p * sin_l * dy + sin_p * dz

    visible = u_comp > 0.0
    if not visible:
        return {
            "visible": False,
            "view_zenith_deg": float("nan"),
            "view_azimuth_deg": float("nan"),
            "slant_range_km": float("nan"),
            "nadir_angle_deg": float("nan"),
            "gsd_cross_km": float("nan"),
            "gsd_radial_km": float("nan"),
            "area_factor": float("nan"),
        }

    cos_vza = max(1e-12, min(1.0, u_comp / slant_m))
    vza_rad = math.acos(cos_vza)
    az_deg = math.degrees(math.atan2(e_comp, n_comp)) % 360.0

    # Off-nadir angle at satellite between nadir (-S/|S|) and viewing ray (P - S)/|P - S|
    dot_nadir = (-sx_ecef * (-dx) - sy_ecef * (-dy)) / (H * slant_m)
    nadir_angle_rad = math.acos(max(-1.0, min(1.0, dot_nadir)))

    # Angular IGFOV defined at equatorial sub-satellite point (altitude h_m)
    igfov_rad = (nadir_gsd_km * 1000.0) / h_m
    slant_km = slant_m / 1000.0
    gsd_cross_km = igfov_rad * slant_km
    gsd_radial_km = gsd_cross_km / cos_vza
    area_factor = (gsd_cross_km * gsd_radial_km) / (nadir_gsd_km ** 2)

    return {
        "visible": True,
        "view_zenith_deg": math.degrees(vza_rad),
        "view_azimuth_deg": az_deg,
        "slant_range_km": slant_km,
        "nadir_angle_deg": math.degrees(nadir_angle_rad),
        "gsd_cross_km": gsd_cross_km,
        "gsd_radial_km": gsd_radial_km,
        "area_factor": area_factor,
    }


# ---------------------------------------------------------------------------
# 4. Exact 3-D Ellipsoidal Cloud-Top Parallax Forward & Inverse Correction
# ---------------------------------------------------------------------------

def cloud_parallax_forward(
    lat_true_deg: float,
    lon_true_deg: float,
    cloud_top_km: float,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> dict[str, float]:
    """Compute apparent (parallax-displaced) ground location for a cloud top at altitude cloud_top_km.

    Traces the exact 3-D ray from the geostationary satellite through the cloud
    top (offset along the outward ellipsoidal normal by ``cloud_top_km``) until
    it intersects the zero-altitude reference ellipsoid.
    """
    if cloud_top_km < 0.0:
        raise ValueError("cloud_top_km must be non-negative")
    H = a + h_m
    lam0 = math.radians(lon_0_deg)
    sx, sy, sz = H * math.cos(lam0), H * math.sin(lam0), 0.0

    cx, cy, cz = geodetic_to_ecef(lat_true_deg, lon_true_deg, cloud_top_km * 1000.0, a=a, b=b)
    # Ray direction from satellite S through cloud top C
    dx, dy, dz = cx - sx, cy - sy, cz - sz
    d_norm = math.sqrt(dx * dx + dy * dy + dz * dz)
    ux, uy, uz = dx / d_norm, dy / d_norm, dz / d_norm

    # Intersect S + t * u with zero-altitude ellipsoid (X/a)^2 + (Y/a)^2 + (Z/b)^2 = 1
    inv_a2 = 1.0 / (a * a)
    inv_b2 = 1.0 / (b * b)
    qa = (ux * ux + uy * uy) * inv_a2 + (uz * uz) * inv_b2
    qb = 2.0 * ((sx * ux + sy * uy) * inv_a2 + (sz * uz) * inv_b2)
    qc = (sx * sx + sy * sy) * inv_a2 + (sz * sz) * inv_b2 - 1.0
    disc = qb * qb - 4.0 * qa * qc

    geom = viewing_geometry_and_footprint(lat_true_deg, lon_true_deg, lon_0_deg=lon_0_deg, h_m=h_m, a=a, b=b)
    if disc < 0.0 or not geom["visible"]:
        return {
            "lat_app_deg": float("nan"),
            "lon_app_deg": float("nan"),
            "shift_km": float("nan"),
            "view_zenith_deg": float("nan"),
            "shift_azimuth_deg": float("nan"),
        }

    t_hit = (-qb - math.sqrt(disc)) / (2.0 * qa)
    gx, gy, gz = sx + t_hit * ux, sy + t_hit * uy, sz + t_hit * uz
    lat_app, lon_app, _ = ecef_to_geodetic(gx, gy, gz, a=a, b=b)
    shift_km = geodesic_distance_km(lat_true_deg, lon_true_deg, lat_app, lon_app, a=a, b=b)
    # Displacement points radially away from satellite (opposite of satellite azimuth)
    shift_az = (float(geom["view_azimuth_deg"]) + 180.0) % 360.0

    return {
        "lat_app_deg": float(lat_app),
        "lon_app_deg": float(lon_app),
        "shift_km": float(shift_km),
        "view_zenith_deg": float(geom["view_zenith_deg"]),
        "shift_azimuth_deg": float(shift_az),
    }


def cloud_parallax_correct(
    lat_app_deg: float,
    lon_app_deg: float,
    cloud_top_km: float,
    lon_0_deg: float = -75.2,
    h_m: float = GOESR_H,
    a: float = WGS84_A,
    b: float = WGS84_B,
) -> dict[str, float]:
    """Invert cloud-top parallax: apparent (lat_app, lon_app) + cloud_top_km -> true (lat, lon).

    First computes the classic Vicente et al. (2002) closed-form intersection with
    the elevated ellipsoid (a + z_c, b + z_c), then refines via Newton iteration
    along the exact satellite viewing ray to satisfy exact geodetic altitude
    h(P(t)) == z_c to sub-millimeter precision (Bielinski 2020).
    """
    if cloud_top_km < 0.0:
        raise ValueError("cloud_top_km must be non-negative")
    H = a + h_m
    lam0 = math.radians(lon_0_deg)
    sx, sy, sz = H * math.cos(lam0), H * math.sin(lam0), 0.0

    gx, gy, gz = geodetic_to_ecef(lat_app_deg, lon_app_deg, 0.0, a=a, b=b)
    dx, dy, dz = gx - sx, gy - sy, gz - sz
    d_norm = math.sqrt(dx * dx + dy * dy + dz * dz)
    ux, uy, uz = dx / d_norm, dy / d_norm, dz / d_norm

    z_m = cloud_top_km * 1000.0
    if z_m == 0.0:
        return {
            "lat_true_deg": float(lat_app_deg),
            "lon_true_deg": float(lon_app_deg),
            "shift_km": 0.0,
            "vicente_residual_m": 0.0,
        }

    # Step 1: Vicente et al. (2002) closed-form elevated-ellipsoid intersection
    ae = a + z_m
    be = b + z_m
    inv_ae2 = 1.0 / (ae * ae)
    inv_be2 = 1.0 / (be * be)
    qa = (ux * ux + uy * uy) * inv_ae2 + (uz * uz) * inv_be2
    qb = 2.0 * ((sx * ux + sy * uy) * inv_ae2 + (sz * uz) * inv_be2)
    qc = (sx * sx + sy * sy) * inv_ae2 + (sz * sz) * inv_be2 - 1.0
    disc = qb * qb - 4.0 * qa * qc
    if disc < 0.0:
        return {
            "lat_true_deg": float("nan"),
            "lon_true_deg": float("nan"),
            "shift_km": float("nan"),
            "vicente_residual_m": float("nan"),
        }

    t = (-qb - math.sqrt(disc)) / (2.0 * qa)
    lat_v, lon_v, _ = ecef_to_geodetic(sx + t * ux, sy + t * uy, sz + t * uz, a=a, b=b)

    # Step 2: Exact Newton refinement for geodetic altitude h(S + t*u) == z_m
    for _ in range(8):
        px, py, pz = sx + t * ux, sy + t * uy, sz + t * uz
        lat_i, lon_i, alt_i = ecef_to_geodetic(px, py, pz, a=a, b=b)
        err_m = alt_i - z_m
        if abs(err_m) < 1e-6:
            break
        # Directional derivative dh/dt = u . n_hat(lat_i, lon_i)
        phi_i = math.radians(lat_i)
        lam_i = math.radians(lon_i)
        nx = math.cos(phi_i) * math.cos(lam_i)
        ny = math.cos(phi_i) * math.sin(lam_i)
        nz = math.sin(phi_i)
        dh_dt = ux * nx + uy * ny + uz * nz
        if abs(dh_dt) < 1e-9:
            break
        t -= err_m / dh_dt

    lat_true, lon_true, _ = ecef_to_geodetic(sx + t * ux, sy + t * uy, sz + t * uz, a=a, b=b)
    shift_km = geodesic_distance_km(lat_true, lon_true, lat_app_deg, lon_app_deg, a=a, b=b)
    vicente_res_m = geodesic_distance_km(lat_true, lon_true, lat_v, lon_v, a=a, b=b) * 1000.0

    return {
        "lat_true_deg": float(lat_true),
        "lon_true_deg": float(lon_true),
        "shift_km": float(shift_km),
        "vicente_residual_m": float(vicente_res_m),
    }


# ---------------------------------------------------------------------------
# 5. Publication Figure Generation
# ---------------------------------------------------------------------------

def plot_projection_and_foreshortening(output_path: Path) -> None:
    """Generate two-panel figure: (a) full-disk pixel foreshortening, (b) sweep='x' vs 'y' error."""
    lon_0 = -75.2
    n_grid = 500
    max_ang_deg = 8.95
    x_deg = np.linspace(-max_ang_deg, max_ang_deg, n_grid)
    y_deg = np.linspace(-max_ang_deg, max_ang_deg, n_grid)
    xx_deg, yy_deg = np.meshgrid(x_deg, y_deg)
    xx_rad = np.deg2rad(xx_deg)
    yy_rad = np.deg2rad(yy_deg)

    # Exact GOES-R sweep='x' inverse across full disk
    lat_x, lon_x = geo_inverse(xx_rad, yy_rad, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="x")
    valid = ~np.isnan(lat_x)

    # Vectorized VZA and pixel area magnification across the disk
    H = GRS80_A + GOESR_H
    e2 = 1.0 - (GRS80_B / GRS80_A) ** 2
    phi = np.deg2rad(np.where(valid, lat_x, 0.0))
    lam = np.deg2rad(np.where(valid, lon_x, lon_0))
    sin_p, cos_p = np.sin(phi), np.cos(phi)
    n_val = GRS80_A / np.sqrt(1.0 - e2 * sin_p * sin_p)
    dlam = lam - math.radians(lon_0)
    px = n_val * cos_p * np.cos(dlam)
    py = n_val * cos_p * np.sin(dlam)
    pz = n_val * (1.0 - e2) * sin_p

    dx, dy, dz = H - px, -py, -pz
    slant = np.sqrt(dx * dx + dy * dy + dz * dz)
    # Outward geodetic unit normal in satellite-aligned ECEF
    u_comp = cos_p * np.cos(dlam) * dx + cos_p * np.sin(dlam) * dy + sin_p * dz
    cos_vza = np.clip(u_comp / slant, 1e-4, 1.0)
    vza_deg = np.where(valid, np.rad2deg(np.arccos(cos_vza)), np.nan)
    area_factor = np.where(valid, ((slant / GOESR_H) ** 2) / cos_vza, np.nan)

    # Vectorized sweep='x' vs sweep='y' error (km) via chord-approximated geodesic
    lat_y, lon_y = geo_inverse(xx_rad, yy_rad, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="y")
    valid_both = valid & (~np.isnan(lat_y))
    p1x, p1y, p1z = geodetic_to_ecef(
        np.where(valid_both, lat_x, 0.0), np.where(valid_both, lon_x, 0.0), 0.0, a=GRS80_A, b=GRS80_B
    )
    p2x, p2y, p2z = geodetic_to_ecef(
        np.where(valid_both, lat_y, 0.0), np.where(valid_both, lon_y, 0.0), 0.0, a=GRS80_A, b=GRS80_B
    )
    # Chord length matches geodesic to <0.001% for errors < 100 km
    sweep_err_km = np.where(
        valid_both,
        np.sqrt((p1x - p2x) ** 2 + (p1y - p2y) ** 2 + (p1z - p2z) ** 2) / 1000.0,
        np.nan,
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.4), dpi=200)
    fig.patch.set_facecolor("white")

    # Helper to draw graticule on a geos panel
    def draw_graticule(ax: plt.Axes, color: str = "white", alpha: float = 0.35) -> None:
        for lat_line in (-60, -30, 0, 30, 60):
            lons = np.linspace(lon_0 - 82, lon_0 + 82, 300)
            lats = np.full_like(lons, lat_line, dtype=float)
            gx, gy = geo_forward(lats, lons, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="x")
            lw = 1.1 if lat_line == 0 else 0.65
            ls = "--" if lat_line == 0 else ":"
            ax.plot(np.rad2deg(gx), np.rad2deg(gy), color=color, lw=lw, ls=ls, alpha=alpha + (0.25 if lat_line == 0 else 0.0))
        for lon_line in (-135, -105, -75.2, -45, -15):
            lats = np.linspace(-82, 82, 300)
            lons = np.full_like(lats, lon_line, dtype=float)
            gx, gy = geo_forward(lats, lons, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="x")
            lw = 1.1 if abs(lon_line - lon_0) < 0.1 else 0.65
            ls = "--" if abs(lon_line - lon_0) < 0.1 else ":"
            ax.plot(np.rad2deg(gx), np.rad2deg(gy), color=color, lw=lw, ls=ls, alpha=alpha + (0.25 if abs(lon_line - lon_0) < 0.1 else 0.0))

    # --- Panel (a): Pixel Area Magnification & VZA Contours ---
    ax1.set_facecolor("#0d1b2a")
    cmap_a = plt.get_cmap("viridis").copy()
    cmap_a.set_bad("#0d1b2a")
    im1 = ax1.pcolormesh(
        xx_deg, yy_deg, np.clip(area_factor, 1.0, 8.0),
        cmap=cmap_a, vmin=1.0, vmax=6.0, shading="auto",
    )
    cs_vza = ax1.contour(
        xx_deg, yy_deg, vza_deg,
        levels=[30, 45, 55, 65, 75],
        colors=["#ffffff", "#ffffff", "#ffe066", "#ff6b6b", "#1e293b"],
        linewidths=[0.9, 1.0, 1.3, 1.8, 1.1],
        linestyles=["-", "-", "-", "--", ":"],
    )
    ax1.clabel(
        cs_vza,
        fmt=lambda v: f"{int(v)}°",
        fontsize=8.5,
        inline=True,
        inline_spacing=3,
        manual=[(-2.5, -3.5), (3.8, -4.5), (-4.5, -5.2), (5.5, 5.5), (6.5, 5.1)],
    )
    draw_graticule(ax1, color="#cbd5e1", alpha=0.35)

    cities_a = [
        ("Nadir\n(0°, 75.2°W)", 0.0, -75.2, (0.5, -1.2)),
        ("Miami", 25.8, -80.2, (-2.6, 0.5)),
        ("Denver", 39.7, -105.0, (-3.1, -1.1)),
        ("Seattle", 47.6, -122.3, (-2.6, 1.1)),
        ("Buenos Aires", -34.6, -58.4, (0.6, -1.2)),
    ]
    for label, clat, clon, (dx_t, dy_t) in cities_a:
        cx, cy = geo_forward(clat, clon, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="x")
        cxd, cyd = math.degrees(cx), math.degrees(cy)
        ax1.plot(cxd, cyd, "o", color="#ffdd00", mec="#111111", mew=0.9, ms=5.5, zorder=6)
        ax1.annotate(
            label, xy=(cxd, cyd), xytext=(cxd + dx_t, cyd + dy_t),
            color="white", fontsize=8.2, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", fc="#0d1b2a", ec="#ffdd00", alpha=0.82, lw=0.7),
            arrowprops=dict(arrowstyle="-", color="#ffdd00", lw=0.9),
            zorder=7,
        )

    cbar1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.03, extend="max")
    cbar1.set_label("Pixel Footprint Area Ratio ($A / A_{\\mathrm{nadir}}$)", fontsize=9.5)
    ax1.set_title("(a) Limb Foreshortening & Viewing Zenith Angle (GOES-East, 75.2°W)", fontsize=10.5, fontweight="bold", pad=9)
    ax1.set_xlabel("East–West Fixed-Grid Angle $x$ (deg)", fontsize=9.5)
    ax1.set_ylabel("North–South Fixed-Grid Angle $y$ (deg)", fontsize=9.5)
    ax1.set_aspect("equal")
    ax1.set_xlim(-max_ang_deg, max_ang_deg)
    ax1.set_ylim(-max_ang_deg, max_ang_deg)
    ax1.text(
        -8.6, -8.55,
        "Red dashed contour: 65° VZA operational limit\n($A/A_{\\mathrm{nadir}} \\approx 2.8\\times$; Earth limb at 8.69°)",
        color="#ffe3e3", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.28", fc="#1b263b", ec="#ff6b6b", alpha=0.9, lw=0.8),
    )

    # --- Panel (b): sweep='x' vs sweep='y' Error Map ---
    ax2.set_facecolor("#0d1b2a")
    cmap_b = plt.get_cmap("magma").copy()
    cmap_b.set_bad("#0d1b2a")
    im2 = ax2.pcolormesh(
        xx_deg, yy_deg, np.clip(sweep_err_km, 0.0, 45.0),
        cmap=cmap_b, vmin=0.0, vmax=40.0, shading="auto",
    )
    cs_err = ax2.contour(
        xx_deg, yy_deg, sweep_err_km,
        levels=[1, 5, 10, 20, 30],
        colors=["#90e0ef", "#ffffff", "#ffffff", "#ffdd00", "#1e293b"],
        linewidths=[0.9, 1.0, 1.1, 1.3, 1.3],
    )
    ax2.clabel(
        cs_err,
        fmt=lambda v: f"{int(v)} km",
        fontsize=8.0,
        inline=True,
        inline_spacing=3,
        manual=[
            (0.4, 7.2), (7.0, -0.35),
            (-3.2, 4.0), (3.2, -4.0),
            (-4.2, -4.8), (4.2, 4.8),
            (-5.0, -5.5), (5.0, -5.5),
            (-6.5, -5.8), (6.5, -5.8), (5.8, 6.3),
        ],
    )
    draw_graticule(ax2, color="#e2e8f0", alpha=0.32)

    # Highlight zero-error axes explicitly
    ax2.axhline(0.0, color="#38bdf8", lw=1.2, ls="--", alpha=0.85)
    ax2.axvline(0.0, color="#38bdf8", lw=1.2, ls="--", alpha=0.85)

    cities_b = [
        ("Miami\n(1.5 km)", 25.8, -80.2, (1.6, 0.4)),
        ("Denver\n(16.1 km)", 39.7, -105.0, (-3.6, -1.6)),
        ("Seattle\n(26.8 km)", 47.6, -122.3, (-2.6, 1.4)),
        ("N. Atlantic\n(25.7 km)", 50.0, -30.0, (0.3, -2.5)),
    ]
    for label, clat, clon, (dx_t, dy_t) in cities_b:
        cx, cy = geo_forward(clat, clon, lon_0_deg=lon_0, h_m=GOESR_H, a=GRS80_A, b=GRS80_B, sweep="x")
        cxd, cyd = math.degrees(cx), math.degrees(cy)
        ax2.plot(cxd, cyd, "s", color="#38bdf8", mec="#0f172a", mew=0.9, ms=5.5, zorder=6)
        ax2.annotate(
            label, xy=(cxd, cyd), xytext=(cxd + dx_t, cyd + dy_t),
            color="white", fontsize=8.0, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", fc="#0d1b2a", ec="#38bdf8", alpha=0.88, lw=0.7),
            arrowprops=dict(arrowstyle="-", color="#38bdf8", lw=0.9),
            zorder=7,
        )

    cbar2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.03, extend="max")
    cbar2.set_label("Geolocation Error if sweep='x' Inverted as sweep='y' (km)", fontsize=9.5)
    ax2.set_title("(b) Axis-Order Trap: GOES-R sweep='x' Inverted with CGMS sweep='y'", fontsize=10.5, fontweight="bold", pad=9)
    ax2.set_xlabel("East–West Fixed-Grid Angle $x$ (deg)", fontsize=9.5)
    ax2.set_ylabel("North–South Fixed-Grid Angle $y$ (deg)", fontsize=9.5)
    ax2.set_aspect("equal")
    ax2.set_xlim(-max_ang_deg, max_ang_deg)
    ax2.set_ylim(-max_ang_deg, max_ang_deg)
    ax2.text(
        -8.6, -8.55,
        "Cyan axes: 0 km error along equator & central meridian\n(naive nadir checks miss 15–30+ km mid-latitude shifts!)",
        color="#e0f2fe", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.28", fc="#1b263b", ec="#38bdf8", alpha=0.9, lw=0.8),
    )

    fig.tight_layout(pad=1.6)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_cloud_parallax_geometry(output_path: Path) -> None:
    """Generate two-panel figure: (a) 3-D parallax ray schematic, (b) displacement vs VZA."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.9), dpi=200, gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.patch.set_facecolor("white")

    # --- Panel (a): Clean Geometric Cross-Section Schematic ---
    ax1.set_xlim(-1.1, 10.6)
    ax1.set_ylim(-1.15, 7.6)
    ax1.axis("off")
    ax1.set_title("(a) Cloud-Top Parallax Viewing Geometry (Vertical Cross-Section)", fontsize=10.5, fontweight="bold", pad=8)

    # Curved Earth surface arc (exaggerated gently for pedagogical clarity)
    xs = np.linspace(-0.9, 10.3, 200)
    ys = 0.75 - 0.012 * (xs - 4.2) ** 2
    ax1.fill_between(xs, -0.85, ys, color="#d8f3dc", alpha=0.85, zorder=1)
    ax1.plot(xs, ys, color="#1b4332", lw=2.2, zorder=2)
    ax1.text(-0.75, -0.15, "WGS84 Reference Ellipsoid\n($z = 0$)", fontsize=8.3, color="#1b4332", fontweight="bold", va="top")

    # True ground point P_true and cloud top C
    x_true = 4.2
    y_true = 0.75
    z_vis = 2.65
    y_cloud = y_true + z_vis

    # Satellite position (upper left, toward sub-satellite direction)
    x_sat, y_sat = 0.4, 6.75

    # Compute ray intersection with curved ground line (visually exact)
    slope = (y_cloud - y_sat) / (x_true - x_sat)
    # Solve y_sat + slope * (x - x_sat) = 0.75 - 0.012 * (x - 4.2)^2
    x_scan = np.linspace(x_true + 0.1, 9.8, 500)
    y_ray = y_sat + slope * (x_scan - x_sat)
    y_gnd = 0.75 - 0.012 * (x_scan - 4.2) ** 2
    idx_hit = int(np.argmin(np.abs(y_ray - y_gnd)))
    x_app, y_app = float(x_scan[idx_hit]), float(y_gnd[idx_hit])

    # Draw stylized cumulonimbus anvil centered over P_true
    cloud_x = np.array([3.3, 3.65, 3.85, 3.25, 3.55, 4.2, 5.15, 5.65, 5.05, 4.75, 4.85, 3.3])
    cloud_y = np.array([0.82, 1.8, 2.7, 3.15, 3.52, 3.68, 3.55, 3.22, 2.95, 2.1, 0.82, 0.82])
    ax1.fill(cloud_x, cloud_y, color="#94a3b8", alpha=0.45, ec="#334155", lw=1.4, zorder=3)
    ax1.annotate(
        "Deep Convective Anvil\n($z_c = 12$–$16\\;\\mathrm{km}$)",
        xy=(4.85, 3.55), xytext=(6.25, 4.65),
        ha="left", fontsize=8.4, fontweight="bold", color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.24", fc="#f8fafc", ec="#64748b", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=1.0),
        zorder=7,
    )

    # Local vertical normal at P_true
    ax1.plot([x_true, x_true], [y_true, 6.2], color="#475569", lw=1.2, ls="--", zorder=3)
    ax1.text(x_true + 0.14, 5.85, "Local Zenith\n(Ellipsoidal Normal)", fontsize=8.2, color="#475569")

    # Satellite icon and ray
    ax1.scatter([x_sat], [y_sat], s=140, marker="s", color="#023e8a", ec="white", lw=1.2, zorder=8)
    ax1.plot([x_sat - 0.55, x_sat + 0.55], [y_sat + 0.35, y_sat - 0.35], color="#0077b6", lw=3.2, zorder=7)
    ax1.text(x_sat + 0.72, y_sat + 0.05, "GEO Satellite\n($H = 42{,}164\\;\\mathrm{km}$)", fontsize=8.6, fontweight="bold", color="#023e8a", va="center")

    # Ray from satellite to cloud top (solid) and extrapolated to apparent ground point (dashed red)
    ax1.plot([x_sat, x_true], [y_sat, y_cloud], color="#d90429", lw=2.2, zorder=5)
    ax1.plot([x_true, x_app], [y_cloud, y_app], color="#d90429", lw=2.0, ls="--", zorder=5)
    ax1.annotate(
        "Line of Sight\nfrom GEO", xy=(2.1, 5.15), xytext=(0.15, 4.15),
        fontsize=8.3, color="#b91c1c", fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.1),
    )

    # Viewing zenith angle arc at cloud top
    theta_ray_deg = math.degrees(math.atan2(y_sat - y_cloud, x_sat - x_true))  # ~139 deg
    arc = Arc((x_true, y_cloud), 2.1, 2.1, angle=0.0, theta1=90.0, theta2=theta_ray_deg, color="#0f766e", lw=1.8, zorder=6)
    ax1.add_patch(arc)
    ax1.text(x_true - 0.68, y_cloud + 1.18, r"$\theta_v$", fontsize=11.5, fontweight="bold", color="#0f766e")

    # Points: Cloud top C, True ground P_true, Apparent ground P_app
    ax1.plot(x_true, y_cloud, "o", color="#d90429", mec="white", mew=1.0, ms=7.0, zorder=8)
    ax1.plot(x_true, y_true, "o", color="#15803d", mec="white", mew=1.0, ms=7.5, zorder=8)
    ax1.plot(x_app, y_app, "D", color="#d90429", mec="white", mew=1.0, ms=7.5, zorder=8)

    # Height bracket z_c
    ax1.annotate(
        "", xy=(x_true - 0.25, y_cloud), xytext=(x_true - 0.25, y_true),
        arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=1.4),
    )
    ax1.text(x_true - 0.42, y_true + 0.65 * z_vis, "$z_c$", fontsize=10.5, fontweight="bold", ha="right", color="#1e293b")

    # Parallax shift double arrow along surface
    ax1.annotate(
        "", xy=(x_app, y_app - 0.32), xytext=(x_true, y_true - 0.32),
        arrowprops=dict(arrowstyle="<->", color="#b91c1c", lw=2.0),
    )
    ax1.text(
        0.5 * (x_true + x_app) + 0.4, y_app - 0.68,
        r"Parallax Shift $\Delta s \approx z_c \tan\theta_v$" + "\n(displaced away from sub-satellite point)",
        fontsize=8.3, fontweight="bold", color="#b91c1c", ha="center", va="top",
    )

    # Callout boxes for P_true and P_app
    ax1.annotate(
        "True Storm Location $P_{\\mathrm{true}}$\n(Weather Radar / Ground Truth)",
        xy=(x_true, y_true), xytext=(-0.85, 1.85),
        fontsize=8.0, fontweight="bold", color="#14532d",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ecfdf5", ec="#15803d", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.1),
    )
    ax1.annotate(
        "Apparent Pixel $P_{\\mathrm{app}}$\n(Uncorrected GEO Image)",
        xy=(x_app, y_app), xytext=(6.65, 2.55),
        fontsize=8.0, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fef2f2", ec="#dc2626", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1),
    )

    # Limb direction indicator
    limb_arr = FancyArrowPatch((7.0, 6.75), (9.8, 6.75), arrowstyle="->,head_length=7,head_width=4", color="#334155", lw=1.6)
    ax1.add_patch(limb_arr)
    ax1.text(8.4, 7.02, "Toward Earth Limb", ha="center", fontsize=8.5, fontweight="bold", color="#334155")

    # --- Panel (b): Exact Ellipsoidal Parallax Displacement Curves ---
    # Sample latitudes northward along central meridian lon = lon_0 (0..66.5 deg -> VZA 0..76 deg)
    lats_curve = np.linspace(0.0, 65.5, 160)
    vzas = np.array([
        float(viewing_geometry_and_footprint(lat, -75.2, lon_0_deg=-75.2)["view_zenith_deg"])
        for lat in lats_curve
    ])

    cloud_heights = [
        (4.0,  "4 km (low cumulus / stratus)", "#64748b", ":"),
        (8.0,  "8 km (mid-level altostratus)", "#0284c7", "-."),
        (12.0, "12 km (mid-latitude Cb anvil)", "#0f766e", "--"),
        (15.0, "15 km (severe supercell top)", "#d97706", "-"),
        (18.0, "18 km (tropical overshooting top)", "#b91c1c", "-"),
    ]
    for z_km, lbl, col, ls in cloud_heights:
        shifts = np.array([
            cloud_parallax_forward(lat, -75.2, z_km, lon_0_deg=-75.2)["shift_km"]
            for lat in lats_curve
        ])
        ax2.plot(vzas, shifts, label=lbl, color=col, ls=ls, lw=2.1)

    # Operational high-zenith shaded band (55..65 deg)
    ax2.axvspan(55.0, 65.0, color="#fef3c7", alpha=0.55, zorder=0)
    ax2.axvline(65.0, color="#dc2626", lw=1.2, ls="--", alpha=0.8)
    ax2.text(60.0, 56.5, "High-VZA\nZone\n(55°–65°)", ha="center", va="top", fontsize=8.0, color="#92400e", fontweight="bold")

    # Concrete operational storm city markers at z_c = 15 km
    examples = [
        ("Miami\n(GOES-E)", 25.8, -80.2, -75.2, 15.0, (7.5, -7.8)),
        ("Tokyo\n(Himawari-9)", 35.7, 139.7, 140.7, 15.0, (-14.5, 6.5)),
        ("Denver\n(GOES-E)", 39.7, -105.0, -75.2, 15.0, (3.2, -10.5)),
        ("Frankfurt\n(MTG-I1)", 50.1, 8.7, 0.0, 15.0, (-18.5, 11.5)),
    ]
    for name, elat, elon, esub, ez, (dx_a, dy_a) in examples:
        res = cloud_parallax_forward(elat, elon, ez, lon_0_deg=esub)
        vx, sy = res["view_zenith_deg"], res["shift_km"]
        ax2.plot(vx, sy, "o", color="#d97706", mec="#111111", mew=1.0, ms=6.2, zorder=6)
        ax2.annotate(
            f"{name}\n({sy:.1f} km)",
            xy=(vx, sy), xytext=(vx + dx_a, sy + dy_a),
            fontsize=7.8, fontweight="bold", color="#1e293b",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#d97706", alpha=0.92, lw=0.8),
            arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.9),
            zorder=7,
        )

    ax2.set_title("(b) Exact Ellipsoidal Parallax Shift vs. Viewing Zenith Angle", fontsize=10.5, fontweight="bold", pad=8)
    ax2.set_xlabel("Local Viewing Zenith Angle $\\theta_v$ (deg)", fontsize=9.5)
    ax2.set_ylabel("Apparent Surface Parallax Displacement $\\Delta s$ (km)", fontsize=9.5)
    ax2.set_xlim(0.0, 74.0)
    ax2.set_ylim(0.0, 60.0)
    ax2.grid(True, alpha=0.3, ls=":")
    ax2.legend(loc="upper left", fontsize=8.3, frameon=True, framealpha=0.94)

    fig.tight_layout(pad=1.6)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# 6. CLI Summary & Verification Runner
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description="Chapter 10 geolocation, projection, and parallax figures & verification")
    parser.add_argument("--no-figures", action="store_true", help="Print verification tables without writing PNG files")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[1]
    if not args.no_figures:
        fig1 = repo_root / "figures" / "fig10_geo_projection_and_foreshortening.png"
        fig2 = repo_root / "figures" / "fig10_cloud_parallax_geometry.png"
        plot_projection_and_foreshortening(fig1)
        plot_cloud_parallax_geometry(fig2)
        print(f"Wrote {fig1}")
        print(f"Wrote {fig2}")

    # Verification summary 1: Round-trip accuracy for both sweep='x' and sweep='y'
    test_pts = [
        ("Nadir (0N, 75.2W)", 0.0, -75.2),
        ("Miami (25.8N, 80.2W)", 25.8, -80.2),
        ("Oklahoma City (35.5N, 97.5W)", 35.5, -97.5),
        ("Denver (39.7N, 105.0W)", 39.7, -105.0),
        ("Seattle (47.6N, 122.3W)", 47.6, -122.3),
        ("North Atlantic (50.0N, 30.0W)", 50.0, -30.0),
        ("Buenos Aires (34.6S, 58.4W)", -34.6, -58.4),
    ]
    print("\n=== Round-Trip Accuracy & sweep='x' vs sweep='y' Error (GOES-East, -75.2 deg) ===")
    for name, lat, lon in test_pts:
        max_rt = 0.0
        for sw in ("x", "y"):
            xr, yr = geo_forward(lat, lon, sweep=sw)
            lat2, lon2 = geo_inverse(xr, yr, sweep=sw)
            max_rt = max(max_rt, abs(lat2 - lat), abs(lon2 - lon))
        mis = sweep_axis_mismatch_km(lat, lon)
        geom = viewing_geometry_and_footprint(lat, lon, nadir_gsd_km=2.0)
        print(
            f"{name:30s} | rt_err={max_rt:.2e} deg | sweep_err={mis['error_km']:6.3f} km | "
            f"VZA={geom['view_zenith_deg']:5.2f} deg | GSD={geom['gsd_cross_km']:.2f}x{geom['gsd_radial_km']:.2f} km "
            f"({geom['area_factor']:.2f}x)"
        )

    # Verification summary 2: Cloud-top parallax forward & exact inverse round-trip
    print("\n=== Cloud-Top Parallax (z_c = 15 km) Forward & Inverse Verification ===")
    storm_pts = [
        ("Miami (GOES-East)", 25.8, -80.2, -75.2, 15.0),
        ("Oklahoma City (GOES-East)", 35.5, -97.5, -75.2, 15.0),
        ("Denver (GOES-East)", 39.7, -105.0, -75.2, 15.0),
        ("Tokyo (Himawari-9)", 35.7, 139.7, 140.7, 15.0),
        ("Seoul (GK-2A)", 37.6, 127.0, 128.2, 15.0),
        ("Frankfurt (MTG-I1)", 50.1, 8.7, 0.0, 15.0),
    ]
    for name, lat, lon, sub_lon, zc in storm_pts:
        fwd = cloud_parallax_forward(lat, lon, zc, lon_0_deg=sub_lon)
        inv = cloud_parallax_correct(fwd["lat_app_deg"], fwd["lon_app_deg"], zc, lon_0_deg=sub_lon)
        rt_deg = max(abs(inv["lat_true_deg"] - lat), abs(inv["lon_true_deg"] - lon))
        print(
            f"{name:26s} | VZA={fwd['view_zenith_deg']:5.2f} deg | shift={fwd['shift_km']:5.2f} km | "
            f"az={fwd['shift_azimuth_deg']:5.1f} deg | inv_rt={rt_deg:.2e} deg | Vicente_res={inv['vicente_residual_m']:4.1f} m"
        )


if __name__ == "__main__":
    main()
