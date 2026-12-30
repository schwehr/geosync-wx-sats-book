#!/usr/bin/env python3
"""Reproducible GEO retrieval, fire/FRP, AMV tracking, RGB, and verification algorithms for Chapter 13.

Generates:
  - figures/fig13_geo_algorithms_fire_amv.png

Provides offline-reproducible geophysical algorithm implementations using only
numpy and matplotlib (zero network access or cloud credentials):
  1. Exact SI Planck spectral radiance B(lambda, T) and inverse brightness
     temperature T_B(lambda, L).
  2. Dozier (1981) dual-band (3.89 / 10.35 um) sub-pixel wildfire forward model
     and globally convergent root-finding inverse solver for fire temperature
     T_f (K) and sub-pixel fire fraction p_f.
  3. Wooster et al. (2003, 2005) middle-infrared (MIR) Fire Radiative Power
     (FRP) radiance formulation in megawatts (MW) and comparison against exact
     Stefan-Boltzmann radiative power.
  4. 2-D FFT zero-mean normalized cross-correlation (NCC) Atmospheric Motion
     Vector (AMV) cloud-drift tracker with parabolic sub-pixel refinement.
  5. EUMETSAT Dust RGB composite recipe, Prata (1989) split-window reverse-
     absorption volcanic ash brightness temperature difference (BTD), and
     Bah, Gunshor & Schmit (2018) GOES-R ABI synthetic green band formula.
  6. Forecast verification metrics: binary contingency scores (POD, FAR, CSI,
     frequency bias) and Roberts & Lean (2008) scale-selective Fractions Skill
     Score (FSS) illustrating the spatial double-penalty problem.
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
# Fundamental SI Physical Constants (CODATA 2018 / SI 2019 Exact)
# ---------------------------------------------------------------------------
H_PLANCK = 6.62607015e-34       # Planck constant (J s)
C_LIGHT = 2.99792458e8          # Speed of light in vacuum (m s^-1)
K_BOLTZ = 1.380649e-23          # Boltzmann constant (J K^-1)
SIGMA_SB = 5.670374419e-8       # Stefan-Boltzmann constant (W m^-2 K^-4)

# First and second radiation constants in SI
C1_RAD = 2.0 * H_PLANCK * C_LIGHT * C_LIGHT    # 1.191042972e-16 W m^2 sr^-1
C2_RAD = (H_PLANCK * C_LIGHT) / K_BOLTZ        # 1.438776877e-2 m K

# Representative Wooster MIR power-law constant a_MIR for GOES-R ABI Band 7 (~3.89 um)
# in units of W m^-2 sr^-1 um^-1 K^-4 (yields sigma/a ~ 18.47 sr um -> 18.47 MW km^-2 per unit dL)
DEFAULT_WOOSTER_A_MIR = 3.07e-9


# ---------------------------------------------------------------------------
# 1. Planck Radiance, Dozier (1981) Dual-Band Fire Solver, & Wooster MIR FRP
# ---------------------------------------------------------------------------

def planck_radiance_um(
    wavelength_um: float | np.ndarray,
    temp_k: float | np.ndarray,
) -> float | np.ndarray:
    """Compute Planck spectral radiance B(lambda, T) in W m^-2 sr^-1 um^-1."""
    scalar = np.isscalar(wavelength_um) and np.isscalar(temp_k)
    lam_um = np.asarray(wavelength_um, dtype=float)
    tk = np.asarray(temp_k, dtype=float)
    if np.any(lam_um <= 0.0) or np.any(tk <= 0.0):
        raise ValueError("wavelength_um and temp_k must be strictly positive")
    lam_m = lam_um * 1.0e-6
    exponent = C2_RAD / (lam_m * tk)
    # Spectral radiance per meter converted to per micrometer (* 1e-6)
    radiance = (C1_RAD / (lam_m ** 5)) / np.expm1(exponent) * 1.0e-6
    return float(radiance) if scalar else radiance


def inverse_planck_bt_k(
    wavelength_um: float | np.ndarray,
    radiance_um: float | np.ndarray,
) -> float | np.ndarray:
    """Invert Planck spectral radiance (W m^-2 sr^-1 um^-1) to brightness temperature (K)."""
    scalar = np.isscalar(wavelength_um) and np.isscalar(radiance_um)
    lam_um = np.asarray(wavelength_um, dtype=float)
    rad = np.asarray(radiance_um, dtype=float)
    if np.any(lam_um <= 0.0) or np.any(rad <= 0.0):
        raise ValueError("wavelength_um and radiance_um must be strictly positive")
    lam_m = lam_um * 1.0e-6
    rad_m = rad * 1.0e6
    bt = C2_RAD / (lam_m * np.log1p(C1_RAD / ((lam_m ** 5) * rad_m)))
    return float(bt) if scalar else bt


def dozier_forward_radiance(
    fire_temp_k: float,
    fire_fraction: float,
    bg_temp_k: float,
    lam_mir_um: float = 3.89,
    lam_tir_um: float = 10.35,
    emissivity_fire: float = 1.0,
    emissivity_bg: float = 1.0,
) -> tuple[float, float]:
    """Forward Dozier (1981) two-component sub-pixel fire radiance model.

    Returns (L_mir, L_tir) in W m^-2 sr^-1 um^-1 for a pixel containing a
    fire of fractional area ``fire_fraction`` at temperature ``fire_temp_k``
    against a uniform ambient background at ``bg_temp_k``.
    """
    if not (0.0 <= fire_fraction <= 1.0):
        raise ValueError("fire_fraction must lie in [0, 1]")
    if fire_temp_k <= 0.0 or bg_temp_k <= 0.0:
        raise ValueError("Temperatures must be strictly positive (K)")

    l_mir = (
        fire_fraction * emissivity_fire * float(planck_radiance_um(lam_mir_um, fire_temp_k))
        + (1.0 - fire_fraction) * emissivity_bg * float(planck_radiance_um(lam_mir_um, bg_temp_k))
    )
    l_tir = (
        fire_fraction * emissivity_fire * float(planck_radiance_um(lam_tir_um, fire_temp_k))
        + (1.0 - fire_fraction) * emissivity_bg * float(planck_radiance_um(lam_tir_um, bg_temp_k))
    )
    return l_mir, l_tir


def solve_dozier_subpixel_fire(
    l_mir: float,
    l_tir: float,
    bg_temp_k: float,
    lam_mir_um: float = 3.89,
    lam_tir_um: float = 10.35,
    pixel_area_km2: float = 4.0,
    t_min_k: float = 350.0,
    t_max_k: float = 2200.0,
    tol_k: float = 1.0e-7,
) -> dict[str, float | bool]:
    """Invert Dozier (1981) dual-band radiances for sub-pixel fire temperature and fraction.

    Eliminates the unknown fire fraction ``p_f`` by taking the ratio of excess
    radiances above background:
        R_obs = (L_mir - B_mir(T_b)) / (L_tir - B_tir(T_b))
              = (B_mir(T_f) - B_mir(T_b)) / (B_tir(T_f) - B_tir(T_b)) = R(T_f).
    Because R(T_f) is strictly monotonically increasing for T_f > T_b when
    lam_mir < lam_tir, bisection guarantees global convergence.
    """
    if lam_mir_um >= lam_tir_um:
        raise ValueError("lam_mir_um must be strictly shorter than lam_tir_um")
    if pixel_area_km2 <= 0.0:
        raise ValueError("pixel_area_km2 must be strictly positive")

    b_mir_bg = float(planck_radiance_um(lam_mir_um, bg_temp_k))
    b_tir_bg = float(planck_radiance_um(lam_tir_um, bg_temp_k))
    dl_mir = l_mir - b_mir_bg
    dl_tir = l_tir - b_tir_bg
    if dl_mir <= 0.0 or dl_tir <= 0.0:
        raise ValueError("Both MIR and TIR pixel radiances must exceed background radiance")

    r_obs = dl_mir / dl_tir

    def ratio_model(t_val: float) -> float:
        num = float(planck_radiance_um(lam_mir_um, t_val)) - b_mir_bg
        den = float(planck_radiance_um(lam_tir_um, t_val)) - b_tir_bg
        return num / den

    lo = max(t_min_k, bg_temp_k + 1.0)
    hi = t_max_k
    f_lo = ratio_model(lo) - r_obs
    f_hi = ratio_model(hi) - r_obs
    if f_lo > 0.0 or f_hi < 0.0:
        return {
            "converged": False,
            "fire_temp_k": float("nan"),
            "fire_fraction": float("nan"),
            "fire_area_m2": float("nan"),
            "frp_stefan_boltzmann_mw": float("nan"),
            "radiance_ratio": r_obs,
        }

    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if (hi - lo) < tol_k:
            break
        if (ratio_model(mid) - r_obs) < 0.0:
            lo = mid
        else:
            hi = mid

    t_fire = 0.5 * (lo + hi)
    p_fire = dl_mir / (float(planck_radiance_um(lam_mir_um, t_fire)) - b_mir_bg)
    fire_area_m2 = p_fire * pixel_area_km2 * 1.0e6
    # Exact Stefan-Boltzmann Fire Radiative Power (MW) for unit fire emissivity
    frp_sb_mw = fire_area_m2 * SIGMA_SB * (t_fire ** 4) * 1.0e-6

    return {
        "converged": True,
        "fire_temp_k": float(t_fire),
        "fire_fraction": float(p_fire),
        "fire_area_m2": float(fire_area_m2),
        "frp_stefan_boltzmann_mw": float(frp_sb_mw),
        "radiance_ratio": float(r_obs),
    }


def compute_wooster_frp_mw(
    l_mir_fire: float | np.ndarray,
    l_mir_bg: float | np.ndarray,
    pixel_area_km2: float = 4.0,
    a_mir: float = DEFAULT_WOOSTER_A_MIR,
    tau_mir: float = 1.0,
) -> float | np.ndarray:
    """Compute Fire Radiative Power (MW) via Wooster et al. (2003, 2005) MIR radiance method.

    Formula:
        FRP_MIR [W] = (A_pixel [m^2] * sigma / (a_MIR * tau_MIR)) * (L_MIR - L_MIR,bg)
    Divided by 1e6 to return megawatts (MW).
    """
    if pixel_area_km2 <= 0.0 or a_mir <= 0.0 or not (0.0 < tau_mir <= 1.0):
        raise ValueError("pixel_area_km2 and a_mir must be > 0, and tau_mir in (0, 1]")
    scalar = np.isscalar(l_mir_fire) and np.isscalar(l_mir_bg)
    dl = np.maximum(0.0, np.asarray(l_mir_fire, dtype=float) - np.asarray(l_mir_bg, dtype=float))
    # (pixel_area_km2 * 1e6 m^2/km^2) * 1e-6 MW/W = pixel_area_km2
    frp_mw = pixel_area_km2 * (SIGMA_SB / (a_mir * tau_mir)) * dl
    return float(frp_mw) if scalar else frp_mw


# ---------------------------------------------------------------------------
# 2. 2-D FFT Zero-Mean Normalized Cross-Correlation AMV Tracker
# ---------------------------------------------------------------------------

def generate_synthetic_cloud_pair(
    shape: tuple[int, int] = (128, 128),
    true_dx_px: float = 6.3,
    true_dy_px: float = -4.2,
    noise_std: float = 0.025,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Synthesize a realistic multi-scale cloud brightness-temperature scene and its advected pair.

    Uses exact Fourier phase-shifting to achieve sub-pixel ground-truth advection
    (``true_dx_px`` eastward/+col, ``true_dy_px`` southward/+row), then adds
    independent Gaussian radiometric noise to both frames.
    """
    ny, nx = shape
    rng = np.random.default_rng(seed)

    # Generate correlated red-noise cloud texture (k^-2.2 power spectrum)
    white = rng.standard_normal((ny, nx))
    fy = np.fft.fftfreq(ny)[:, None]
    fx = np.fft.fftfreq(nx)[None, :]
    k = np.hypot(fx, fy)
    # Band-pass cloud scales (suppress DC and Nyquist grid noise)
    safe_k = np.where(k > 0.0, k, 1.0)
    spectral_amp = np.where(k > 0.0, (safe_k ** -1.6) * np.exp(-((safe_k / 0.22) ** 2)), 0.0)
    spec0 = np.fft.fft2(white) * spectral_amp
    base0 = np.fft.ifft2(spec0).real
    base0 = (base0 - base0.mean()) / (base0.std() + 1.0e-12)

    # Add a distinct convective cloud cluster for clear visual interpretation
    yy, xx = np.mgrid[0:ny, 0:nx]
    cluster = (
        1.8 * np.exp(-(((xx - nx * 0.48) ** 2) / 140.0 + ((yy - ny * 0.52) ** 2) / 95.0))
        + 1.2 * np.exp(-(((xx - nx * 0.56) ** 2) / 70.0 + ((yy - ny * 0.45) ** 2) / 60.0))
    )
    field0_clean = base0 + cluster

    # Exact sub-pixel Fourier phase shift: F(x - dx, y - dy) <-> exp(-2 pi i (fx*dx + fy*dy))
    phase_ramp = np.exp(-2.0j * np.pi * (fx * true_dx_px + fy * true_dy_px))
    field1_clean = np.fft.ifft2(np.fft.fft2(field0_clean) * phase_ramp).real

    frame_t0 = field0_clean + rng.normal(0.0, noise_std, size=(ny, nx))
    frame_t1 = field1_clean + rng.normal(0.0, noise_std, size=(ny, nx))
    return frame_t0, frame_t1


def track_amv_fft_ncc(
    frame_t0: np.ndarray,
    frame_t1: np.ndarray,
    template_center: tuple[int, int] | None = None,
    template_size: int = 32,
    max_lag_px: int = 16,
    pixel_size_km: float = 2.0,
    dt_s: float = 600.0,
) -> dict[str, float | np.ndarray]:
    """Track an Atmospheric Motion Vector (AMV) via exact 2-D FFT normalized cross-correlation.

    Extracts a ``template_size x template_size`` target chip from ``frame_t0``
    centered at ``(row_c, col_c)`` and correlates it across a search box of
    ``+/- max_lag_px`` in ``frame_t1`` using 2-D FFT cross-correlation and local
    variance normalization (exact Pearson correlation in [-1, 1]), followed by
    2-D parabolic sub-pixel peak refinement.
    """
    if frame_t0.shape != frame_t1.shape or frame_t0.ndim != 2:
        raise ValueError("frame_t0 and frame_t1 must be 2-D arrays of identical shape")
    if dt_s <= 0.0 or pixel_size_km <= 0.0:
        raise ValueError("dt_s and pixel_size_km must be strictly positive")

    ny, nx = frame_t0.shape
    half = template_size // 2
    if template_center is None:
        r0, c0 = ny // 2, nx // 2
    else:
        r0, c0 = int(template_center[0]), int(template_center[1])

    tr_start, tr_end = r0 - half, r0 - half + template_size
    tc_start, tc_end = c0 - half, c0 - half + template_size
    sr_start, sr_end = tr_start - max_lag_px, tr_end + max_lag_px
    sc_start, sc_end = tc_start - max_lag_px, tc_end + max_lag_px

    if sr_start < 0 or sc_start < 0 or sr_end > ny or sc_end > nx:
        raise ValueError("Search window exceeds image boundaries; reduce max_lag_px or adjust center")

    tmpl = np.asarray(frame_t0[tr_start:tr_end, tc_start:tc_end], dtype=float)
    search = np.asarray(frame_t1[sr_start:sr_end, sc_start:sc_end], dtype=float)

    tmpl_zm = tmpl - tmpl.mean()
    tmpl_norm = float(np.sqrt(np.sum(tmpl_zm * tmpl_zm)))
    if tmpl_norm < 1.0e-12:
        raise ValueError("Template patch has near-zero variance; cannot track")

    th, tw = tmpl_zm.shape
    sh, sw = search.shape
    out_h = sh - th + 1   # 2 * max_lag_px + 1
    out_w = sw - tw + 1

    # Zero-padded linear 2-D FFT correlation: sum(search[r:r+th, c:c+tw] * tmpl_zm)
    fft_h = 1 << (sh + th - 1).bit_length()
    fft_w = 1 << (sw + tw - 1).bit_length()
    f_search = np.fft.rfft2(search, s=(fft_h, fft_w))
    f_tmpl_rev = np.fft.rfft2(tmpl_zm[::-1, ::-1], s=(fft_h, fft_w))
    corr_full = np.fft.irfft2(f_search * f_tmpl_rev, s=(fft_h, fft_w))
    numer = corr_full[th - 1 : th - 1 + out_h, tw - 1 : tw - 1 + out_w]

    # Exact local window sums via 2-D summed-area tables for variance normalization
    def window_sum(arr: np.ndarray, wh: int, ww: int) -> np.ndarray:
        sat = np.pad(arr, ((1, 0), (1, 0)), mode="constant").cumsum(axis=0).cumsum(axis=1)
        return sat[wh:, ww:] - sat[:-wh, ww:] - sat[wh:, :-ww] + sat[:-wh, :-ww]

    n_pix = float(th * tw)
    s1 = window_sum(search, th, tw)
    s2 = window_sum(search * search, th, tw)
    local_var = np.maximum(0.0, s2 - (s1 * s1) / n_pix)
    denom = tmpl_norm * np.sqrt(local_var)
    ncc_surface = np.where(denom > 1.0e-12, numer / denom, 0.0)
    ncc_surface = np.clip(ncc_surface, -1.0, 1.0)

    # Locate integer peak and apply 3-point parabolic sub-pixel refinement
    peak_idx = np.unravel_index(int(np.argmax(ncc_surface)), ncc_surface.shape)
    pr, pc = int(peak_idx[0]), int(peak_idx[1])
    peak_ncc = float(ncc_surface[pr, pc])

    sub_r = 0.0
    if 0 < pr < out_h - 1:
        y_m, y_0, y_p = ncc_surface[pr - 1, pc], ncc_surface[pr, pc], ncc_surface[pr + 1, pc]
        d_r = 2.0 * (y_m - 2.0 * y_0 + y_p)
        if abs(d_r) > 1.0e-12:
            sub_r = float(np.clip((y_m - y_p) / d_r, -0.5, 0.5))

    sub_c = 0.0
    if 0 < pc < out_w - 1:
        x_m, x_0, x_p = ncc_surface[pr, pc - 1], ncc_surface[pr, pc], ncc_surface[pr, pc + 1]
        d_c = 2.0 * (x_m - 2.0 * x_0 + x_p)
        if abs(d_c) > 1.0e-12:
            sub_c = float(np.clip((x_m - x_p) / d_c, -0.5, 0.5))

    dy_px = (pr - max_lag_px) + sub_r
    dx_px = (pc - max_lag_px) + sub_c

    # Convert pixel displacement to meteorological wind components (u: East+, v: North+)
    # Note: image row increases southward, so v = -dy_px * pixel_size_m / dt_s
    scale_m_s = (pixel_size_km * 1000.0) / dt_s
    u_m_s = dx_px * scale_m_s
    v_m_s = -dy_px * scale_m_s
    speed_m_s = math.hypot(u_m_s, v_m_s)

    return {
        "dx_px": float(dx_px),
        "dy_px": float(dy_px),
        "u_m_s": float(u_m_s),
        "v_m_s": float(v_m_s),
        "speed_m_s": float(speed_m_s),
        "peak_ncc": peak_ncc,
        "ncc_surface": ncc_surface,
    }


# ---------------------------------------------------------------------------
# 3. EUMETSAT Multispectral RGBs, Volcanic Ash BTD, & Synthetic Green
# ---------------------------------------------------------------------------

def stretch_gamma(
    values: float | np.ndarray,
    vmin: float,
    vmax: float,
    gamma: float = 1.0,
    invert: bool = False,
) -> float | np.ndarray:
    """Apply WMO/EUMETSAT linear stretch and gamma curve to [0, 1] display intensity."""
    if vmax == vmin or gamma <= 0.0:
        raise ValueError("vmax must differ from vmin and gamma must be positive")
    scalar = np.isscalar(values)
    x = np.asarray(values, dtype=float)
    norm = np.clip((x - vmin) / (vmax - vmin), 0.0, 1.0)
    if invert:
        norm = 1.0 - norm
    out = norm ** (1.0 / gamma)
    return float(out) if scalar else out


def compute_eumetsat_dust_rgb(
    bt_87_k: float | np.ndarray,
    bt_108_k: float | np.ndarray,
    bt_120_k: float | np.ndarray,
) -> np.ndarray:
    """Compute the standard EUMETSAT Dust RGB (normalized floats in [0, 1]).

    Recipe (SEVIRI/FCI/ABI heritage):
      - Red:   BT(12.0) - BT(10.8)  in [-4.0, +2.0] K,  gamma = 1.0
      - Green: BT(10.8) - BT(8.7)   in [ 0.0, +15.0] K, gamma = 2.5
      - Blue:  BT(10.8)             in [261.0, 289.0] K, gamma = 1.0
    Silicate mineral dust (and volcanic ash) exhibits reverse absorption
    (BT12.0 > BT10.8 -> high Red) and low 10.8 - 8.7 BTD (-> low Green) over
    warm surfaces (-> moderate-high Blue), rendering vividly magenta/pink.
    """
    b87 = np.asarray(bt_87_k, dtype=float)
    b108 = np.asarray(bt_108_k, dtype=float)
    b120 = np.asarray(bt_120_k, dtype=float)

    r = stretch_gamma(b120 - b108, -4.0, 2.0, gamma=1.0)
    g = stretch_gamma(b108 - b87, 0.0, 15.0, gamma=2.5)
    b = stretch_gamma(b108, 261.0, 289.0, gamma=1.0)
    return np.stack([r, g, b], axis=-1)


def compute_ash_reverse_absorption_btd(
    bt_108_k: float | np.ndarray,
    bt_120_k: float | np.ndarray,
    ash_threshold_k: float = -0.5,
) -> dict[str, float | bool | np.ndarray]:
    """Compute Prata (1989) reverse-absorption volcanic ash split-window BTD (T_10.8 - T_12.0)."""
    scalar = np.isscalar(bt_108_k) and np.isscalar(bt_120_k)
    btd = np.asarray(bt_108_k, dtype=float) - np.asarray(bt_120_k, dtype=float)
    flag = btd < ash_threshold_k
    if scalar:
        return {"btd_108_120_k": float(btd), "ash_flag": bool(flag)}
    return {"btd_108_120_k": btd, "ash_flag": flag}


def compute_bah_synthetic_green(
    refl_blue: float | np.ndarray,
    refl_red: float | np.ndarray,
    refl_veggie: float | np.ndarray,
) -> float | np.ndarray:
    """Compute GOES-R ABI synthetic green reflectance (Bah, Gunshor & Schmit 2018).

    Linear blend calibrated against Himawari-8 AHI Band 2 (0.51 um):
        R_green = 0.45 * R_red(0.64 um) + 0.10 * R_veggie(0.86 um) + 0.45 * R_blue(0.47 um)
    """
    scalar = np.isscalar(refl_blue) and np.isscalar(refl_red) and np.isscalar(refl_veggie)
    out = (
        0.45 * np.asarray(refl_red, dtype=float)
        + 0.10 * np.asarray(refl_veggie, dtype=float)
        + 0.45 * np.asarray(refl_blue, dtype=float)
    )
    out = np.clip(out, 0.0, 1.0)
    return float(out) if scalar else out


# ---------------------------------------------------------------------------
# 4. Verification Metrics: Contingency Scores (CSI) & Fractions Skill Score (FSS)
# ---------------------------------------------------------------------------

def compute_contingency_metrics(
    forecast: np.ndarray,
    observed: np.ndarray,
    threshold: float,
) -> dict[str, float]:
    """Compute binary contingency table and skill scores (POD, FAR, CSI, bias)."""
    f = np.asarray(forecast, dtype=float) >= threshold
    o = np.asarray(observed, dtype=float) >= threshold
    if f.shape != o.shape:
        raise ValueError("forecast and observed arrays must have identical shape")

    hits = int(np.sum(f & o))
    misses = int(np.sum((~f) & o))
    false_alarms = int(np.sum(f & (~o)))
    correct_neg = int(np.sum((~f) & (~o)))

    pod = hits / (hits + misses) if (hits + misses) > 0 else float("nan")
    far = false_alarms / (hits + false_alarms) if (hits + false_alarms) > 0 else 0.0
    csi = hits / (hits + misses + false_alarms) if (hits + misses + false_alarms) > 0 else 0.0
    bias = (hits + false_alarms) / (hits + misses) if (hits + misses) > 0 else float("nan")

    return {
        "hits": float(hits),
        "misses": float(misses),
        "false_alarms": float(false_alarms),
        "correct_negatives": float(correct_neg),
        "pod": float(pod),
        "far": float(far),
        "csi": float(csi),
        "bias": float(bias),
    }


def compute_fractions_skill_score(
    forecast: np.ndarray,
    observed: np.ndarray,
    threshold: float,
    neighborhood_px: int,
) -> float:
    """Compute the Roberts & Lean (2008) Fractions Skill Score (FSS) at window size ``neighborhood_px``.

    Uses zero-padded uniform neighborhood averaging (consistent with standard
    domain-boundary verification) to compute fractional coverages F_n and O_n:
        FSS(n) = 1 - mean((F_n - O_n)^2) / (mean(F_n^2) + mean(O_n^2))
    """
    if neighborhood_px < 1 or neighborhood_px % 2 == 0:
        raise ValueError("neighborhood_px must be a positive odd integer (1, 3, 5, ...)")
    f_bin = (np.asarray(forecast, dtype=float) >= threshold).astype(float)
    o_bin = (np.asarray(observed, dtype=float) >= threshold).astype(float)
    if f_bin.shape != o_bin.shape or f_bin.ndim != 2:
        raise ValueError("forecast and observed must be 2-D arrays of identical shape")

    if neighborhood_px == 1:
        f_frac, o_frac = f_bin, o_bin
    else:
        pad = neighborhood_px // 2

        def box_mean(arr: np.ndarray) -> np.ndarray:
            padded = np.pad(arr, ((pad, pad), (pad, pad)), mode="constant", constant_values=0.0)
            sat = np.pad(padded, ((1, 0), (1, 0)), mode="constant").cumsum(axis=0).cumsum(axis=1)
            n = neighborhood_px
            sums = sat[n:, n:] - sat[:-n, n:] - sat[n:, :-n] + sat[:-n, :-n]
            return sums / float(n * n)

        f_frac = box_mean(f_bin)
        o_frac = box_mean(o_bin)

    fbs = float(np.mean((f_frac - o_frac) ** 2))
    fbs_ref = float(np.mean(f_frac ** 2) + np.mean(o_frac ** 2))
    if fbs_ref == 0.0:
        return 1.0
    return float(1.0 - fbs / fbs_ref)


# ---------------------------------------------------------------------------
# 5. Publication Figure Generation
# ---------------------------------------------------------------------------

def plot_algorithms_figure(output_path: Path) -> None:
    """Generate 3-panel publication figure for Chapter 13."""
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), dpi=220)
    fig.patch.set_facecolor("white")

    # =========================================================================
    # Panel (a): Dozier Dual-Band Fire Inversion & Wooster MIR FRP Plateau
    # =========================================================================
    ax1 = axes[0]
    t_grid = np.linspace(500.0, 1600.0, 220)
    bg_k = 300.0
    b_mir_bg = float(planck_radiance_um(3.89, bg_k))
    b_tir_bg = float(planck_radiance_um(10.35, bg_k))

    # Dozier excess radiance ratio R(T_f) = dL_3.89 / dL_10.35
    dl_mir = planck_radiance_um(3.89, t_grid) - b_mir_bg
    dl_tir = planck_radiance_um(10.35, t_grid) - b_tir_bg
    dozier_ratio = dl_mir / dl_tir

    # Wooster MIR FRP / Exact Stefan-Boltzmann FRP ratio across T_f
    p_demo = 0.002  # 0.2% of 4 km^2 pixel = 8,000 m^2 flaming front
    l_mir_demo_arr = p_demo * planck_radiance_um(3.89, t_grid) + (1.0 - p_demo) * b_mir_bg
    frp_wooster_arr = compute_wooster_frp_mw(l_mir_demo_arr, b_mir_bg, pixel_area_km2=4.0, a_mir=DEFAULT_WOOSTER_A_MIR)
    frp_sb_arr = (p_demo * 4.0e6) * SIGMA_SB * (t_grid ** 4) * 1.0e-6
    frp_ratio = frp_wooster_arr / frp_sb_arr

    # Shade typical flaming wildfire temperature regime (650 - 1350 K)
    ax1.axvspan(650.0, 1350.0, color="#fef3c7", alpha=0.65, zorder=0)
    ax1.text(1000.0, 18.8, "Flaming Wildfire\nRegime (650–1350 K)", ha="center", va="top",
             fontsize=7.8, fontweight="bold", color="#92400e")

    ln1 = ax1.plot(t_grid, dozier_ratio, color="#b91c1c", lw=2.2, label="Dozier ratio $\\Delta L_{3.89}/\\Delta L_{10.35}$")
    ax1.set_xlabel("Sub-Pixel Fire Temperature $T_f$ (K)", fontsize=9.2)
    ax1.set_ylabel("Dozier Excess-Radiance Ratio $R(T_f)$", fontsize=9.2, color="#b91c1c")
    ax1.tick_params(axis="y", labelcolor="#b91c1c", labelsize=8.5)
    ax1.tick_params(axis="x", labelsize=8.5)
    ax1.set_xlim(500.0, 1600.0)
    ax1.set_ylim(0.0, 20.0)
    ax1.grid(True, alpha=0.28, ls=":")

    # Mark exact worked inversion point at T_f = 950 K
    l_m_pt, l_t_pt = dozier_forward_radiance(950.0, 0.002, bg_k)
    inv_pt = solve_dozier_subpixel_fire(l_m_pt, l_t_pt, bg_k, pixel_area_km2=4.0)
    ax1.plot(inv_pt["fire_temp_k"], inv_pt["radiance_ratio"], "o", color="#b91c1c", mec="white", mew=1.0, ms=7.0, zorder=6)
    ax1.annotate(
        f"Worked Inversion\n$T_f = {inv_pt['fire_temp_k']:.0f}\\;\\mathrm{{K}}$, $p_f = 0.2\\%$\nFRP = {inv_pt['frp_stefan_boltzmann_mw']:.1f} MW",
        xy=(inv_pt["fire_temp_k"], inv_pt["radiance_ratio"]),
        xytext=(520.0, 12.6),
        fontsize=7.6, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#b91c1c", lw=0.85, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.0),
        zorder=7,
    )

    ax1_r = ax1.twinx()
    ln2 = ax1_r.plot(t_grid, frp_ratio, color="#0369a1", lw=2.0, ls="--", label="$\\mathrm{FRP}_{\\mathrm{MIR}} / \\mathrm{FRP}_{\\mathrm{SB}}$")
    ax1_r.axhline(1.0, color="#64748b", lw=0.9, ls=":")
    ax1_r.set_ylabel("Wooster MIR / Stefan–Boltzmann Ratio", fontsize=9.2, color="#0369a1")
    ax1_r.tick_params(axis="y", labelcolor="#0369a1", labelsize=8.5)
    ax1_r.set_ylim(0.50, 1.45)

    lines_a = ln1 + ln2
    labels_a = [l.get_label() for l in lines_a]
    ax1.legend(lines_a, labels_a, loc="lower right", fontsize=7.6, frameon=True, framealpha=0.94)
    ax1.set_title("(a) Dozier Dual-Band Fire & Wooster FRP", fontsize=10.2, fontweight="bold", pad=8)

    # =========================================================================
    # Panel (b): 2-D FFT Normalized Cross-Correlation AMV Surface
    # =========================================================================
    ax2 = axes[1]
    true_dx, true_dy = 6.3, -4.2
    f0, f1 = generate_synthetic_cloud_pair(shape=(128, 128), true_dx_px=true_dx, true_dy_px=true_dy, noise_std=0.025, seed=42)
    amv = track_amv_fft_ncc(f0, f1, template_size=32, max_lag_px=16, pixel_size_km=2.0, dt_s=600.0)
    ncc = amv["ncc_surface"]
    lags = np.arange(-16, 17)
    llx, lly = np.meshgrid(lags, lags)

    im2 = ax2.pcolormesh(llx, lly, ncc, cmap="viridis", vmin=-0.35, vmax=1.0, shading="auto")
    ax2.contour(llx, lly, ncc, levels=[0.2, 0.5, 0.8], colors="white", linewidths=0.75, alpha=0.65)
    ax2.axhline(0.0, color="#cbd5e1", lw=0.8, ls=":")
    ax2.axvline(0.0, color="#cbd5e1", lw=0.8, ls=":")

    # Draw sleek displacement vector from origin (0, 0) to recovered NCC peak
    ax2.annotate(
        "", xy=(amv["dx_px"], amv["dy_px"]), xytext=(0.0, 0.0),
        arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.32", color="#ffdd00", lw=2.0),
        zorder=6,
    )
    ax2.plot(true_dx, true_dy, "x", color="#ff4d6d", ms=8.5, mew=2.0, zorder=8, label="True shift")
    ax2.plot(amv["dx_px"], amv["dy_px"], "o", mfc="none", mec="#ffdd00", ms=10.0, mew=1.7, zorder=7, label="FFT-NCC peak")

    err_px = math.hypot(amv["dx_px"] - true_dx, amv["dy_px"] - true_dy)
    ax2.text(
        -15.2, -14.8,
        f"True: $(\\Delta x, \\Delta y) = ({true_dx:+.2f}, {true_dy:+.2f})$ px\n"
        f"Est.:  $(\\Delta x, \\Delta y) = ({amv['dx_px']:+.2f}, {amv['dy_px']:+.2f})$ px\n"
        f"Err = {err_px:.3f} px | Peak NCC = {amv['peak_ncc']:.3f}\n"
        f"Wind: $u = {amv['u_m_s']:+.1f},\\; v = {amv['v_m_s']:+.1f}\\;\\mathrm{{m\\,s^{{-1}}}}$",
        va="top", ha="left", fontsize=7.4, color="white", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", fc="#0f172a", ec="#ffdd00", alpha=0.88, lw=0.85),
        zorder=9,
    )

    cbar2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.03)
    cbar2.set_label("Normalized Cross-Correlation", fontsize=8.8)
    cbar2.ax.tick_params(labelsize=8.0)
    ax2.set_xlim(-16, 16)
    ax2.set_ylim(16, -16)  # Image row convention: negative dy is northward (up)
    ax2.set_aspect("equal")
    ax2.set_xlabel("East–West Lag $\\Delta x$ (pixels; $2\\;\\mathrm{km/px}$)", fontsize=9.2)
    ax2.set_ylabel("North–South Lag $\\Delta y$ (pixels; North up)", fontsize=9.2)
    ax2.tick_params(labelsize=8.5)
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)
    ax2.set_title("(b) 2-D FFT-NCC AMV Cloud-Drift Surface", fontsize=10.2, fontweight="bold", pad=8)

    # =========================================================================
    # Panel (c): Spatial Verification — Double-Penalty (CSI vs. Roberts & Lean FSS)
    # =========================================================================
    ax3 = axes[2]
    grid_n = 96
    yy, xx = np.mgrid[0:grid_n, 0:grid_n]
    # Compact convective precipitation core (~8 km diameter on 2 km grid)
    obs_rain = 45.0 * np.exp(-(((xx - 40.0) ** 2 + (yy - 48.0) ** 2) / (2.0 * 2.2 ** 2)))
    thresh = 10.0  # mm h^-1 heavy rain threshold
    base_rate = float(np.mean(obs_rain >= thresh))
    fss_uniform = 0.5 + 0.5 * base_rate

    scales_px = [1, 3, 5, 7, 9, 13, 17, 21, 25, 31]
    scales_km = [n * 2.0 for n in scales_px]

    shifts = [
        (1, "2 km shift (1 px)", "#0f766e", "-"),
        (3, "6 km shift (3 px)", "#d97706", "--"),
        (7, "14 km shift (7 px)", "#b91c1c", "-."),
    ]
    csi_values = {}
    fss_curves: dict[int, list[float]] = {}
    for shift_px, lbl, col, ls in shifts:
        fcst_rain = 45.0 * np.exp(-(((xx - (40.0 + shift_px)) ** 2 + (yy - 48.0) ** 2) / (2.0 * 2.2 ** 2)))
        csi_val = compute_contingency_metrics(fcst_rain, obs_rain, thresh)["csi"]
        csi_values[shift_px] = csi_val
        fss_vals = [compute_fractions_skill_score(fcst_rain, obs_rain, thresh, n) for n in scales_px]
        fss_curves[shift_px] = fss_vals
        ax3.plot(scales_km, fss_vals, marker="o", ms=4.2, color=col, ls=ls, lw=2.0,
                 label=f"{lbl} (grid CSI = {csi_val:.2f})")

    ax3.axhline(fss_uniform, color="#334155", lw=1.3, ls=":")
    ax3.text(62.0, fss_uniform + 0.022, f"Useful skill $\\mathrm{{FSS}}_{{\\mathrm{{unif}}}} = {fss_uniform:.2f}$",
             ha="right", va="bottom", fontsize=7.8, fontweight="bold", color="#334155")

    fss_14_at_34km = fss_curves[7][scales_px.index(17)]
    ax3.annotate(
        f"Double-penalty collapse:\n14 km shift gives CSI = {csi_values[7]:.2f}\n"
        f"at 2 km grid scale, yet\nFSS = {fss_14_at_34km:.2f} by 34 km scale",
        xy=(2.0, fss_curves[7][0]), xytext=(26.0, 0.07),
        fontsize=7.5, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.26", fc="#fff5f5", ec="#b91c1c", lw=0.85, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.0),
    )

    ax3.set_xlabel("Spatial Verification Neighborhood Scale $L$ (km)", fontsize=9.2)
    ax3.set_ylabel("Fractions Skill Score (FSS)", fontsize=9.2)
    ax3.set_xlim(0.0, 64.0)
    ax3.set_ylim(-0.04, 1.04)
    ax3.grid(True, alpha=0.28, ls=":")
    ax3.tick_params(labelsize=8.5)
    ax3.legend(loc="center right", fontsize=7.4, frameon=True, framealpha=0.94, bbox_to_anchor=(0.99, 0.39))
    ax3.set_title("(c) Spatial Verification: Double-Penalty & FSS", fontsize=10.2, fontweight="bold", pad=8)

    fig.tight_layout(pad=1.5)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# 6. CLI Verification Summary
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description="Chapter 13 GEO algorithms demonstration & figure generator")
    parser.add_argument("--no-figures", action="store_true", help="Run verification printout without saving PNG")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[1]
    if not args.no_figures:
        fig_path = repo_root / "figures" / "fig13_geo_algorithms_fire_amv.png"
        plot_algorithms_figure(fig_path)
        print(f"Wrote {fig_path}")

    # 1. Dozier Fire + Wooster FRP Verification
    t_true, p_true, t_bg = 950.0, 0.002, 300.0
    l_mir, l_tir = dozier_forward_radiance(t_true, p_true, t_bg)
    inv = solve_dozier_subpixel_fire(l_mir, l_tir, t_bg, pixel_area_km2=4.0)
    b_mir_bg = float(planck_radiance_um(3.89, t_bg))
    frp_w = compute_wooster_frp_mw(l_mir, b_mir_bg, pixel_area_km2=4.0)
    print("\n=== 1. Dozier Dual-Band Fire Inversion & Wooster MIR FRP (4 km^2 ABI Pixel) ===")
    print(
        f"True: T_f={t_true:.1f} K, p_f={p_true:.4f} | "
        f"Inv: T_f={inv['fire_temp_k']:.5f} K, p_f={inv['fire_fraction']:.7f} | "
        f"FRP_SB={inv['frp_stefan_boltzmann_mw']:.2f} MW, FRP_Wooster={frp_w:.2f} MW "
        f"(ratio={frp_w / inv['frp_stefan_boltzmann_mw']:.3f})"
    )

    # 2. 2-D FFT-NCC AMV Verification
    f0, f1 = generate_synthetic_cloud_pair(shape=(128, 128), true_dx_px=6.3, true_dy_px=-4.2, noise_std=0.025, seed=42)
    amv = track_amv_fft_ncc(f0, f1, template_size=32, max_lag_px=16, pixel_size_km=2.0, dt_s=600.0)
    err_px = math.hypot(amv["dx_px"] - 6.3, amv["dy_px"] - (-4.2))
    print("\n=== 2. 2-D FFT-NCC AMV Tracking Verification (2 km/px, dt=600 s) ===")
    print(
        f"True=(+6.30, -4.20) px | Est=({amv['dx_px']:+.3f}, {amv['dy_px']:+.3f}) px | "
        f"err={err_px:.4f} px | peak_NCC={amv['peak_ncc']:.4f} | "
        f"u={amv['u_m_s']:+.2f} m/s, v={amv['v_m_s']:+.2f} m/s (speed={amv['speed_m_s']:.2f} m/s)"
    )

    # 3. EUMETSAT Dust RGB, Prata Ash BTD, and Bah Synthetic Green Verification
    dust_rgb = compute_eumetsat_dust_rgb(bt_87_k=289.0, bt_108_k=290.0, bt_120_k=292.0)
    ash_check = compute_ash_reverse_absorption_btd(bt_108_k=262.0, bt_120_k=266.5)
    syn_g = compute_bah_synthetic_green(refl_blue=0.12, refl_red=0.10, refl_veggie=0.45)
    print("\n=== 3. Multispectral RGB, Volcanic Ash BTD, & Synthetic Green Verification ===")
    print(f"Dust plume EUMETSAT RGB (magenta expected): R={dust_rgb[0]:.2f}, G={dust_rgb[1]:.2f}, B={dust_rgb[2]:.2f}")
    print(f"Volcanic ash BTD(10.8-12.0): {ash_check['btd_108_120_k']:+.2f} K | ash_flag={ash_check['ash_flag']}")
    print(f"Bah et al. (2018) synthetic green (vegetated pixel): {syn_g:.4f}")

    # 4. CSI vs FSS Verification (14 km / 7 px Storm Shift)
    yy, xx = np.mgrid[0:96, 0:96]
    obs = 45.0 * np.exp(-(((xx - 40.0) ** 2 + (yy - 48.0) ** 2) / (2.0 * 2.2 ** 2)))
    fcst_shift7 = 45.0 * np.exp(-(((xx - 47.0) ** 2 + (yy - 48.0) ** 2) / (2.0 * 2.2 ** 2)))
    cm = compute_contingency_metrics(fcst_shift7, obs, 10.0)
    fss1 = compute_fractions_skill_score(fcst_shift7, obs, 10.0, 1)
    fss17 = compute_fractions_skill_score(fcst_shift7, obs, 10.0, 17)
    fss25 = compute_fractions_skill_score(fcst_shift7, obs, 10.0, 25)
    print("\n=== 4. Double-Penalty Verification (14 km / 7 px Storm Shift) ===")
    print(f"Grid-scale CSI={cm['csi']:.3f}, FSS(2 km)={fss1:.3f}, FSS(34 km)={fss17:.3f}, FSS(50 km)={fss25:.3f}")


if __name__ == "__main__":
    main()
