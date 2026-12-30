#!/usr/bin/env python3
"""Reproducible cross-platform orbit, resolution, cadence, and GEO bus trade space for Chapter 14.

Generates:
  - figures/fig14_orbit_resolution_cadence_trade.png

Exposes pure, offline-testable astrodynamics, diffraction optics, RF link-loss,
and cross-platform mission catalog functions comparing:
  1. The seven operational geostationary (GEO) meteorological constellations
     (GOES-18/19, MTG-I1/S1/I2, Himawari-9, FY-4B/4C, INSAT-3DR/3DS,
     GK-2A/2B, Elektro-L Nos. 2-5),
  2. Non-GEO Earth observation spacecraft (polar weather JPSS/Metop/FY-3/MODIS,
     high-resolution land imaging Landsat 8/9, Sentinel-2, PlanetScope, Maxar,
     active SAR Sentinel-1/NISAR/ICEYE, HEO Arktika-M, and Sun-Earth L1
     DSCOVR EPIC / SOLAR-1), and
  3. Non-weather geosynchronous spacecraft (commercial HTS/VHTS and all-electric
     FSS telecoms, SBAS/hosted payloads such as Intelsat 40e/TEMPO, defense
     IR early warning, and on-orbit servicing vehicles MEV-1/2).

Runs completely offline using numpy and matplotlib.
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
from matplotlib.patches import FancyBboxPatch
import numpy as np

# WGS84 / IAU physical constants
R_EARTH_KM = 6378.137          # Equatorial Earth radius (km)
MU_EARTH_KM3_S2 = 398600.4418  # Earth gravitational parameter (km^3 s^-2)
C_LIGHT_M_S = 299792458.0      # Speed of light in vacuum (m s^-1)
H_GEO_KM = 35786.0             # Nominal geostationary altitude (km)
H_L1_KM = 1500000.0            # Nominal Sun-Earth L1 distance from Earth (km)


def diffraction_gsd_m(wavelength_m: float, altitude_km: float, aperture_m: float) -> float:
    """Return Rayleigh diffraction-limited nadir GSD (m): 1.22 * lambda * H / D."""
    if wavelength_m <= 0.0 or altitude_km <= 0.0 or aperture_m <= 0.0:
        raise ValueError("wavelength_m, altitude_km, and aperture_m must all be positive.")
    return 1.22 * wavelength_m * (altitude_km * 1000.0) / aperture_m


def required_aperture_m(wavelength_m: float, altitude_km: float, target_gsd_m: float) -> float:
    """Return minimum circular aperture diameter D (m) to meet target nadir GSD (m)."""
    if wavelength_m <= 0.0 or altitude_km <= 0.0 or target_gsd_m <= 0.0:
        raise ValueError("wavelength_m, altitude_km, and target_gsd_m must all be positive.")
    return 1.22 * wavelength_m * (altitude_km * 1000.0) / target_gsd_m


def circular_orbital_period_s(altitude_km: float) -> float:
    """Return two-body Keplerian circular orbital period (s) at altitude_km above WGS84 equator."""
    if altitude_km <= 0.0:
        raise ValueError("altitude_km must be positive.")
    a_km = R_EARTH_KM + altitude_km
    return 2.0 * math.pi * math.sqrt((a_km ** 3) / MU_EARTH_KM3_S2)


def leo_swath_width_km(altitude_km: float, max_off_nadir_deg: float) -> float:
    """Return spherical-Earth ground swath width (km) for symmetric half-angle max_off_nadir_deg."""
    if altitude_km <= 0.0 or not (0.0 < max_off_nadir_deg < 90.0):
        raise ValueError("altitude_km must be > 0 and max_off_nadir_deg in (0, 90).")
    eta = math.radians(max_off_nadir_deg)
    sin_gamma = ((R_EARTH_KM + altitude_km) / R_EARTH_KM) * math.sin(eta)
    if sin_gamma >= 1.0:
        raise ValueError("max_off_nadir_deg exceeds Earth limb horizon angle for this altitude.")
    central_half_angle = math.asin(sin_gamma) - eta
    return 2.0 * R_EARTH_KM * central_half_angle


def equatorial_revisit_hours(
    altitude_km: float,
    swath_km: float,
    num_satellites: int = 1,
    daylight_only: bool = True,
    sidelap_fraction: float = 0.0,
) -> float:
    """Estimate first-order equatorial revisit interval (h) for a polar-orbiting constellation.

    Uses full equatorial circumference divided by effective non-overlapping swath
    width times orbital period; halves interval when both ascending and descending
    passes are usable (thermal IR, microwave, or active SAR).
    """
    if altitude_km <= 0.0 or swath_km <= 0.0 or num_satellites < 1:
        raise ValueError("altitude_km > 0, swath_km > 0, and num_satellites >= 1 required.")
    if not (0.0 <= sidelap_fraction < 1.0):
        raise ValueError("sidelap_fraction must be in [0, 1).")
    eff_swath = swath_km * (1.0 - sidelap_fraction)
    circumference_km = 2.0 * math.pi * R_EARTH_KM
    period_h = circular_orbital_period_s(altitude_km) / 3600.0
    passes_per_day_factor = 1.0 if daylight_only else 2.0
    return (circumference_km / (num_satellites * eff_swath * passes_per_day_factor)) * period_h


def free_space_path_loss_db(slant_range_km: float, freq_ghz: float) -> float:
    """Return isotropic free-space path loss (dB) at slant_range_km and carrier freq_ghz."""
    if slant_range_km <= 0.0 or freq_ghz <= 0.0:
        raise ValueError("slant_range_km and freq_ghz must be positive.")
    r_m = slant_range_km * 1000.0
    f_hz = freq_ghz * 1.0e9
    return 20.0 * math.log10(4.0 * math.pi * r_m * f_hz / C_LIGHT_M_S)


# Representative multi-orbit Earth observation mission catalog anchored to primary sources
EO_TRADE_SPACE_CATALOG: list[dict[str, Any]] = [
    # --- GEO Weather ---
    {
        "id": "goes_abi_meso",
        "label": "GOES-18/19 ABI (Meso)",
        "regime": "GEO Weather",
        "orbit_km": 35786.0,
        "revisit_s": 60.0,
        "best_gsd_m": 500.0,
        "ir_gsd_m": 2000.0,
        "swath_km": 1000.0,
        "sensor_type": "Passive Vis/IR",
    },
    {
        "id": "goes_abi_fd",
        "label": "GOES-18/19 ABI / AHI / AMI (FD)",
        "regime": "GEO Weather",
        "orbit_km": 35786.0,
        "revisit_s": 600.0,
        "best_gsd_m": 500.0,
        "ir_gsd_m": 2000.0,
        "swath_km": 12742.0,
        "sensor_type": "Passive Vis/IR",
    },
    {
        "id": "mtg_fci_hrfi",
        "label": "MTG-I1/I2 FCI (HRFI RSS)",
        "regime": "GEO Weather",
        "orbit_km": 35786.0,
        "revisit_s": 150.0,
        "best_gsd_m": 500.0,
        "ir_gsd_m": 1000.0,
        "swath_km": 5000.0,
        "sensor_type": "Passive Vis/IR",
    },
    {
        "id": "fy4b_ghi",
        "label": "FY-4B GHI (Rapid)",
        "regime": "GEO Weather",
        "orbit_km": 35786.0,
        "revisit_s": 60.0,
        "best_gsd_m": 250.0,
        "ir_gsd_m": None,
        "swath_km": 2000.0,
        "sensor_type": "Passive Vis",
    },
    {
        "id": "insat3ds_elektro",
        "label": "INSAT-3DS / Elektro-L",
        "regime": "GEO Weather",
        "orbit_km": 35786.0,
        "revisit_s": 1800.0,
        "best_gsd_m": 1000.0,
        "ir_gsd_m": 4000.0,
        "swath_km": 12742.0,
        "sensor_type": "Passive Vis/IR",
    },
    # --- HEO & L1 ---
    {
        "id": "arktika_m",
        "label": "Arktika-M (2-sat HEO)",
        "regime": "HEO / L1 Synoptic",
        "orbit_km": 39000.0,
        "revisit_s": 900.0,
        "best_gsd_m": 1000.0,
        "ir_gsd_m": 4000.0,
        "swath_km": 11000.0,
        "sensor_type": "Passive Vis/IR",
    },
    {
        "id": "dscovr_epic",
        "label": "DSCOVR EPIC (L1)",
        "regime": "HEO / L1 Synoptic",
        "orbit_km": 1500000.0,
        "revisit_s": 4800.0,
        "best_gsd_m": 10000.0,
        "ir_gsd_m": None,
        "swath_km": 12742.0,
        "sensor_type": "Passive UV/Vis/NIR",
    },
    # --- Polar Weather & Moderate-Res ---
    {
        "id": "jpss_viirs",
        "label": "JPSS VIIRS (NOAA-20/21)",
        "regime": "Polar Weather (LEO)",
        "orbit_km": 824.0,
        "revisit_s": 43200.0,   # ~12 h single sat day+night (6 h pair)
        "best_gsd_m": 375.0,
        "ir_gsd_m": 375.0,
        "swath_km": 3060.0,
        "sensor_type": "Passive Vis/IR/DNB",
    },
    {
        "id": "jpss_atms",
        "label": "JPSS ATMS (Microwave)",
        "regime": "Polar Weather (LEO)",
        "orbit_km": 824.0,
        "revisit_s": 43200.0,
        "best_gsd_m": 16000.0,  # 183 GHz nadir footprint
        "ir_gsd_m": None,
        "swath_km": 2600.0,
        "sensor_type": "Passive Microwave",
    },
    {
        "id": "metop_iasi",
        "label": "Metop / Metop-SG (Vis/IR)",
        "regime": "Polar Weather (LEO)",
        "orbit_km": 817.0,
        "revisit_s": 43200.0,
        "best_gsd_m": 1100.0,   # AVHRR/METimage 500-1100 m
        "ir_gsd_m": 12000.0,    # IASI footprint
        "swath_km": 2900.0,
        "sensor_type": "Passive Vis/IR/MW",
    },
    {
        "id": "modis_aqua",
        "label": "Terra/Aqua MODIS",
        "regime": "Polar Weather (LEO)",
        "orbit_km": 705.0,
        "revisit_s": 86400.0,
        "best_gsd_m": 250.0,
        "ir_gsd_m": 1000.0,
        "swath_km": 2330.0,
        "sensor_type": "Passive Vis/IR",
    },
    # --- High-Res Land Imaging & SAR ---
    {
        "id": "landsat_8_9",
        "label": "Landsat 8/9 OLI (Pair)",
        "regime": "Land Optical (LEO)",
        "orbit_km": 705.0,
        "revisit_s": 8.0 * 86400.0,   # 16 d single / 8 d pair
        "best_gsd_m": 15.0,           # 15 m pan / 30 m MS / 100 m TIR
        "ir_gsd_m": 100.0,
        "swath_km": 185.0,
        "sensor_type": "Passive Vis/SWIR/TIR",
    },
    {
        "id": "sentinel_2",
        "label": "Sentinel-2 MSI (Pair)",
        "regime": "Land Optical (LEO)",
        "orbit_km": 786.0,
        "revisit_s": 5.0 * 86400.0,
        "best_gsd_m": 10.0,
        "ir_gsd_m": None,
        "swath_km": 290.0,
        "sensor_type": "Passive Vis/SWIR",
    },
    {
        "id": "planetscope",
        "label": "PlanetScope Flock (~130+)",
        "regime": "Commercial Optical/VHR",
        "orbit_km": 475.0,
        "revisit_s": 86400.0,
        "best_gsd_m": 3.0,
        "ir_gsd_m": None,
        "swath_km": 32.5,
        "sensor_type": "Passive Vis/NIR",
    },
    {
        "id": "worldview_3",
        "label": "Maxar WorldView-3 (Tasked)",
        "regime": "Commercial Optical/VHR",
        "orbit_km": 617.0,
        "revisit_s": 1.0 * 86400.0,   # Agile off-nadir tasked revisit
        "best_gsd_m": 0.31,
        "ir_gsd_m": None,
        "swath_km": 13.1,
        "sensor_type": "Passive Pan/MS",
    },
    {
        "id": "sentinel_1",
        "label": "Sentinel-1 C-SAR (Pair)",
        "regime": "Active SAR (LEO)",
        "orbit_km": 693.0,
        "revisit_s": 6.0 * 86400.0,
        "best_gsd_m": 5.0,            # IW 5 x 20 m
        "ir_gsd_m": None,
        "swath_km": 250.0,
        "sensor_type": "Active C-band SAR",
    },
    {
        "id": "nisar",
        "label": "NASA-ISRO NISAR (L+S)",
        "regime": "Active SAR (LEO)",
        "orbit_km": 747.0,
        "revisit_s": 12.0 * 86400.0,
        "best_gsd_m": 3.0,            # 3-10 m mode-dependent
        "ir_gsd_m": None,
        "swath_km": 240.0,
        "sensor_type": "Active L/S-band SAR",
    },
    {
        "id": "iceye",
        "label": "ICEYE X-SAR (Constell.)",
        "regime": "Active SAR (LEO)",
        "orbit_km": 570.0,
        "revisit_s": 86400.0,         # Sub-daily to daily tasked
        "best_gsd_m": 0.5,            # Spotlight sub-meter
        "ir_gsd_m": None,
        "swath_km": 5.0,
        "sensor_type": "Active X-band SAR",
    },
]

# Representative GEO spacecraft comparison: Weather vs. Comms, Hosted, and On-Orbit Servicing
GEO_SPACECRAFT_CLASS_CATALOG: list[dict[str, Any]] = [
    {
        "id": "goes_18_19",
        "label": "GOES-18/19",
        "mission_class": "GEO Weather",
        "launch_mass_t": 5.192,
        "eol_power_kw": 4.13,
        "pointing_urad": 2.0,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "mtg_i1_i2",
        "label": "MTG-I1/I2",
        "mission_class": "GEO Weather",
        "launch_mass_t": 3.760,
        "eol_power_kw": 2.00,
        "pointing_urad": 2.5,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "himawari_9",
        "label": "Himawari-9",
        "mission_class": "GEO Weather",
        "launch_mass_t": 3.500,
        "eol_power_kw": 2.60,
        "pointing_urad": 2.0,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "fy4b_4c",
        "label": "FY-4B/4C",
        "mission_class": "GEO Weather",
        "launch_mass_t": 5.400,
        "eol_power_kw": 3.20,
        "pointing_urad": 3.0,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "insat_3ds",
        "label": "INSAT-3DS",
        "mission_class": "GEO Weather",
        "launch_mass_t": 2.275,
        "eol_power_kw": 1.70,
        "pointing_urad": 5.0,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "gk2a",
        "label": "GK-2A",
        "mission_class": "GEO Weather",
        "launch_mass_t": 3.507,
        "eol_power_kw": 2.62,
        "pointing_urad": 2.0,
        "propulsion": "Chemical biprop.",
    },
    {
        "id": "elektro_l5",
        "label": "Elektro-L No. 5",
        "mission_class": "GEO Weather",
        "launch_mass_t": 2.120,
        "eol_power_kw": 1.70,
        "pointing_urad": 10.0,
        "propulsion": "Direct-GEO + monoprop.",
    },
    # --- Commercial GEO Comms & Hosted ---
    {
        "id": "viasat_3",
        "label": "ViaSat-3 (VHTS)",
        "mission_class": "Commercial Comms (HTS/VHTS)",
        "launch_mass_t": 6.400,
        "eol_power_kw": 25.00,
        "pointing_urad": 1000.0,
        "propulsion": "All-electric",
    },
    {
        "id": "konnect_vhts",
        "label": "Konnect VHTS",
        "mission_class": "Commercial Comms (HTS/VHTS)",
        "launch_mass_t": 6.396,
        "eol_power_kw": 20.00,
        "pointing_urad": 1000.0,
        "propulsion": "All-electric",
    },
    {
        "id": "boeing_702sp",
        "label": "Boeing 702SP (All-Elec FSS)",
        "mission_class": "Commercial Comms (HTS/VHTS)",
        "launch_mass_t": 2.200,
        "eol_power_kw": 8.00,
        "pointing_urad": 1200.0,
        "propulsion": "All-electric",
    },
    {
        "id": "intelsat_40e_tempo",
        "label": "Intelsat 40e + TEMPO",
        "mission_class": "Hosted EO on Comms Bus",
        "launch_mass_t": 5.588,
        "eol_power_kw": 16.00,
        "pointing_urad": 200.0,  # Bus-level; TEMPO uses internal fine mirror
        "propulsion": "Chemical + electric SK",
    },
    # --- On-Orbit Servicing ---
    {
        "id": "mev_1_2",
        "label": "MEV-1/2 (Servicer)",
        "mission_class": "GEO On-Orbit Servicer",
        "launch_mass_t": 2.326,
        "eol_power_kw": 5.00,
        "pointing_urad": 500.0,
        "propulsion": "Hybrid chem + Hall EP",
    },
]


def get_eo_trade_space_catalog() -> list[dict[str, Any]]:
    """Return a copy of the multi-orbit Earth observation trade-space catalog."""
    return [dict(item) for item in EO_TRADE_SPACE_CATALOG]


def get_geo_spacecraft_class_catalog() -> list[dict[str, Any]]:
    """Return a copy of the GEO weather vs. commercial/servicing spacecraft catalog."""
    return [dict(item) for item in GEO_SPACECRAFT_CLASS_CATALOG]


def generate_trade_space_figure(output_path: Path | str) -> Path:
    """Generate the 3-panel Chapter 14 publication figure comparing orbits, optics, and GEO buses."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10.0,
        "axes.labelsize": 8.8,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
    })

    fig = plt.figure(figsize=(15.5, 9.8), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.05, 1.0], hspace=0.34, wspace=0.26)
    ax1 = fig.add_subplot(gs[0, :])   # Wide top panel: Resolution vs. Revisit Trade Space
    ax2 = fig.add_subplot(gs[1, 0])   # Bottom-left: Diffraction aperture scaling vs. altitude
    ax3 = fig.add_subplot(gs[1, 1])   # Bottom-right: GEO Weather vs. Other GEO Spacecraft

    # ------------------------------------------------------------------
    # Panel (a): Spatial Resolution (GSD, m) vs. Temporal Revisit (s)
    # ------------------------------------------------------------------
    regime_styles = {
        "GEO Weather": ("#1f5aa6", "o", 72),
        "HEO / L1 Synoptic": ("#7b3294", "D", 66),
        "Polar Weather (LEO)": ("#00887a", "s", 66),
        "Land Optical (LEO)": ("#d95f02", "^", 74),
        "Commercial Optical/VHR": ("#e31a1c", "P", 74),
        "Active SAR (LEO)": ("#636363", "v", 70),
    }

    # Subtle regime background bands
    ax1.axvspan(25, 3600, color="#dbe9f6", alpha=0.32, zorder=0)
    ax1.axvspan(25000, 1.2e5, color="#d8f0ec", alpha=0.30, zorder=0)
    ax1.axvspan(3.0e5, 2.2e6, color="#fde8d2", alpha=0.30, zorder=0)

    ax1.text(190, 9.2e4, "GEO / HEO Continuous\nNowcasting Regime", color="#1b4984",
             fontsize=8.3, fontweight="bold", ha="center", va="top")
    ax1.text(5.8e4, 9.2e4, "Daily / Sub-Daily\nPolar & SmallSat", color="#00665c",
             fontsize=8.3, fontweight="bold", ha="center", va="top")
    ax1.text(8.5e5, 9.2e4, "Multi-Day Land &\nInSAR Mapping", color="#a64800",
             fontsize=8.3, fontweight="bold", ha="center", va="top")

    # Careful manual label offsets (in display points) to guarantee zero overlap
    label_offsets_a: dict[str, tuple[float, float, str]] = {
        "goes_abi_meso": (-4, 18, "left"),
        "goes_abi_fd": (10, -16, "left"),
        "mtg_fci_hrfi": (10, -15, "left"),
        "fy4b_ghi": (10, -12, "left"),
        "insat3ds_elektro": (10, 10, "left"),
        "arktika_m": (-8, 16, "right"),
        "dscovr_epic": (10, -10, "left"),
        "jpss_viirs": (-10, 6, "right"),
        "jpss_atms": (10, 0, "left"),
        "metop_iasi": (10, 8, "left"),
        "modis_aqua": (10, -8, "left"),
        "landsat_8_9": (10, 6, "left"),
        "sentinel_2": (-10, 12, "right"),
        "planetscope": (-10, 2, "right"),
        "worldview_3": (10, 0, "left"),
        "sentinel_1": (-10, -2, "right"),
        "nisar": (-6, -16, "right"),
        "iceye": (-10, 6, "right"),
    }

    for rec in EO_TRADE_SPACE_CATALOG:
        color, marker, size = regime_styles[rec["regime"]]
        x = rec["revisit_s"]
        y = rec["best_gsd_m"]
        ax1.scatter(x, y, c=color, marker=marker, s=size, edgecolor="white", linewidth=0.8, zorder=4)
        dx, dy, ha = label_offsets_a[rec["id"]]
        ax1.annotate(
            rec["label"],
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            fontsize=7.6,
            color="#1e1e1e",
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.65, "shrinkA": 2, "shrinkB": 4},
            zorder=5,
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(25.0, 3.8e6)
    ax1.set_ylim(0.16, 1.35e5)
    ax1.set_xticks([30, 60, 600, 3600, 43200, 86400, 5 * 86400, 12 * 86400])
    ax1.set_xticklabels(["30 s", "1 min", "10 min", "1 h", "12 h", "1 d", "5 d", "12 d"])
    ax1.set_yticks([0.3, 1, 10, 100, 1000, 10000])
    ax1.set_yticklabels(["0.3 m", "1 m", "10 m", "100 m", "1 km", "10 km"])
    ax1.set_xlabel("Effective Temporal Revisit Interval (log scale)")
    ax1.set_ylabel("Best Spatial Resolution / Nadir GSD (log scale)")
    ax1.set_title("(a) Earth-Observation Trade Space: Spatial Resolution vs. Temporal Cadence Across Orbits", fontweight="bold", loc="left")
    ax1.grid(True, which="major", linestyle="--", alpha=0.35, zorder=1)

    legend_handles_a = [
        Line2D([0], [0], marker=m, color="w", label=reg, markerfacecolor=c, markersize=7.5)
        for reg, (c, m, _) in regime_styles.items()
    ]
    ax1.legend(handles=legend_handles_a, loc="lower left", ncol=3, frameon=True, facecolor="white", framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (b): Diffraction-Limited Aperture Scaling vs. Altitude
    # ------------------------------------------------------------------
    alts_km = np.logspace(np.log10(450.0), np.log10(1.6e6), 400)
    curves = [
        ("10 m GSD @ 0.64 µm (VIS Land)", 0.64e-6, 10.0, "#d95f02", "-"),
        ("500 m GSD @ 0.64 µm (GEO VIS)", 0.64e-6, 500.0, "#1f5aa6", "-"),
        ("2 km GSD @ 10.8 µm (GEO TIR)", 10.8e-6, 2000.0, "#7b3294", "--"),
        ("10 km GSD @ 183 GHz (MW Sounder)", C_LIGHT_M_S / 183.0e9, 10000.0, "#00887a", "-."),
    ]
    for cname, lam_m, gsd_m, col, ls in curves:
        diam = np.array([required_aperture_m(lam_m, float(h), gsd_m) for h in alts_km])
        ax2.plot(alts_km, diam, label=cname, color=col, linestyle=ls, linewidth=2.0)

    # Fairing diameter envelope (~5 m monolithic fairing limit)
    ax2.axhline(5.0, color="#c0392b", linestyle=":", linewidth=1.6, zorder=2)
    ax2.text(560.0, 5.7, "Conventional ~5 m rocket fairing envelope", color="#c0392b",
             fontsize=7.4, fontweight="bold", ha="left", va="bottom",
             bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})

    # Vertical reference orbit lines
    for h_ref, lbl, x_off in [(705.0, "LEO\n(~705 km)", 1.08), (H_GEO_KM, "GEO\n(35,786 km)", 0.78), (H_L1_KM, "L1\n(1.5M km)", 0.65)]:
        ax2.axvline(h_ref, color="#666666", linestyle="--", linewidth=0.9, alpha=0.65, zorder=1)
        ax2.text(h_ref * x_off, 0.014, lbl, fontsize=7.4, color="#333333",
                 ha="left" if x_off > 1.0 else "right", va="bottom",
                 bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": "none", "alpha": 0.75})

    # Highlight two concrete engineering points: ABI/FCI ~0.24 m TIR @ GEO and 183 GHz GEO ~7.2 m dish
    d_geo_tir = required_aperture_m(10.8e-6, H_GEO_KM, 2000.0)
    d_geo_mw = required_aperture_m(C_LIGHT_M_S / 183.0e9, H_GEO_KM, 10000.0)
    ax2.scatter([H_GEO_KM, H_GEO_KM], [d_geo_tir, d_geo_mw], c=["#7b3294", "#00887a"], s=52, zorder=5, edgecolor="white")
    ax2.annotate(f"GEO TIR 2 km\n({d_geo_tir:.2f} m)", xy=(H_GEO_KM, d_geo_tir), xytext=(38, -2),
                 textcoords="offset points", fontsize=7.4, color="#5b2270",
                 arrowprops={"arrowstyle": "->", "color": "#5b2270", "lw": 0.85},
                 bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})
    ax2.annotate(f"GEO 183 GHz\n10 km ({d_geo_mw:.1f} m)", xy=(H_GEO_KM, d_geo_mw), xytext=(-96, 8),
                 textcoords="offset points", fontsize=7.4, color="#00665c",
                 arrowprops={"arrowstyle": "->", "color": "#00665c", "lw": 0.85},
                 bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(450.0, 2.0e6)
    ax2.set_ylim(0.01, 300.0)
    ax2.set_xlabel("Orbital Altitude Above Equator, H (km, log scale)")
    ax2.set_ylabel("Minimum Diffraction Aperture Diameter, D (m)")
    ax2.set_title("(b) Diffraction Aperture Law: D = 1.22 λ H / GSD", fontweight="bold", loc="left")
    ax2.grid(True, which="major", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (c): GEO Spacecraft Architecture (Mass vs. EOL Solar Power, log Y)
    # ------------------------------------------------------------------
    geo_styles = {
        "GEO Weather": ("#1f5aa6", "o", 74),
        "Commercial Comms (HTS/VHTS)": ("#e31a1c", "s", 74),
        "Hosted EO on Comms Bus": ("#ff7f00", "^", 82),
        "GEO On-Orbit Servicer": ("#33a02c", "D", 70),
    }

    # Shaded pointing-stability regime boxes (in data coords on log-Y axis)
    weather_box = FancyBboxPatch((1.85, 1.25), 3.85, 3.35, boxstyle="round,pad=0.06",
                                 facecolor="#dbe9f6", edgecolor="#1f5aa6", linestyle="--", linewidth=1.0, alpha=0.40, zorder=1)
    comms_box = FancyBboxPatch((1.95, 6.8), 4.75, 24.5, boxstyle="round,pad=0.06",
                               facecolor="#fde0dd", edgecolor="#e31a1c", linestyle="--", linewidth=1.0, alpha=0.32, zorder=1)
    ax3.add_patch(weather_box)
    ax3.add_patch(comms_box)

    ax3.text(3.85, 0.96, "Weather GEO: 1.7–4.1 kW | ultra-low jitter (~1–10 µrad)",
             color="#1b4984", fontsize=7.5, fontweight="bold", ha="center", va="bottom")
    ax3.text(5.35, 34.5, "Commercial HTS/VHTS:\n8–25+ kW | RF pointing (~1,000 µrad)",
             color="#a50f15", fontsize=7.4, fontweight="bold", ha="center", va="bottom")

    offsets_c: dict[str, tuple[float, float, str]] = {
        "goes_18_19": (-10, 12, "right"),
        "mtg_i1_i2": (10, -10, "left"),
        "himawari_9": (-10, 11, "right"),
        "fy4b_4c": (10, -6, "left"),
        "insat_3ds": (10, 10, "left"),
        "gk2a": (10, 10, "left"),
        "elektro_l5": (-8, -14, "left"),
        "viasat_3": (-10, -6, "right"),
        "konnect_vhts": (-10, -4, "right"),
        "boeing_702sp": (10, 4, "left"),
        "intelsat_40e_tempo": (-10, -8, "right"),
        "mev_1_2": (10, 2, "left"),
    }

    for rec in GEO_SPACECRAFT_CLASS_CATALOG:
        col, mk, sz = geo_styles[rec["mission_class"]]
        mx = rec["launch_mass_t"]
        py = rec["eol_power_kw"]
        ax3.scatter(mx, py, c=col, marker=mk, s=sz, edgecolor="white", linewidth=0.8, zorder=4)
        dx, dy, ha = offsets_c[rec["id"]]
        ax3.annotate(
            rec["label"],
            xy=(mx, py),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            fontsize=7.4,
            color="#1e1e1e",
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.65, "shrinkA": 2, "shrinkB": 4},
            zorder=5,
        )

    ax3.set_yscale("log")
    ax3.set_xlim(1.3, 7.0)
    ax3.set_ylim(0.88, 52.0)
    ax3.set_yticks([1, 2, 5, 10, 20, 30])
    ax3.set_yticklabels(["1", "2", "5", "10", "20", "30"])
    ax3.set_xlabel("Launch (Wet) Mass (metric tons)")
    ax3.set_ylabel("End-of-Life Solar Array Power (kW, log scale)")
    ax3.set_title("(c) GEO Spacecraft Classes: Weather vs. Comms, Hosted & OOS", fontweight="bold", loc="left")
    ax3.grid(True, which="major", linestyle="--", alpha=0.35, zorder=0)

    legend_handles_c = [
        Line2D([0], [0], marker=m, color="w", label=cls, markerfacecolor=c, markersize=7.0)
        for cls, (c, m, _) in geo_styles.items()
    ]
    ax3.legend(handles=legend_handles_c, loc="upper left", frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle(
        "Cross-Platform Earth Observation and Geosynchronous Spacecraft Trade Space (2026 Operational Baseline)",
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Chapter 14 trade-space figure and summary.")
    parser.add_argument(
        "--output",
        default="figures/fig14_orbit_resolution_cadence_trade.png",
        help="Output PNG path",
    )
    args = parser.parse_args()
    out = generate_trade_space_figure(args.output)

    print(f"Generated: {out}")
    print(f"GEO vs LEO (705 km) FSPL penalty at 8.2 GHz: "
          f"{free_space_path_loss_db(H_GEO_KM, 8.2) - free_space_path_loss_db(705.0, 8.2):.2f} dB")
    print(f"Required aperture @ GEO for 10 m VIS (0.64 um): "
          f"{required_aperture_m(0.64e-6, H_GEO_KM, 10.0):.2f} m")
    print(f"Required aperture @ GEO for 2 km TIR (10.8 um): "
          f"{required_aperture_m(10.8e-6, H_GEO_KM, 2000.0):.2f} m")
    print(f"Required aperture @ GEO for 10 km MW (183 GHz): "
          f"{required_aperture_m(C_LIGHT_M_S / 183.0e9, H_GEO_KM, 10000.0):.2f} m")
    print(f"Landsat-like LEO (705 km, 185 km swath, 7.3% sidelap) revisit: "
          f"{equatorial_revisit_hours(705.0, 185.0, 1, True, 0.073) / 24.0:.2f} days")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
