#!/usr/bin/env python3
"""Reproducible global GEO weather-satellite bus comparison for Chapter 5.

Generates:
  - figures/fig05_global_geo_bus_comparison.png

Compares launch mass, end-of-life (EOL) solar-array power, specific power, and
nominal design life across all seven global geostationary meteorological
constellations (GOES, Meteosat, Himawari, Fengyun, INSAT, Cheollian, Elektro-L)
plus Russia's Navigator-derived Arktika-M HEO companion, contrasting
spin-stabilized and three-axis stabilized spacecraft buses.

All figures are anchored to primary agency documentation, WMO OSCAR records,
and peer-reviewed literature, and run completely offline with numpy and
matplotlib.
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

G0_M_S2 = 9.80665  # Standard gravity (m s^-2)

# Primary-source bus catalog across all 7 global GEO weather fleets + Arktika-M HEO.
# Each entry documents representative flight-model launch (wet) mass, EOL solar power,
# and nominal design life from agency fact sheets, peer-reviewed papers, and WMO OSCAR.
GLOBAL_BUS_CATALOG: list[dict[str, Any]] = [
    # --- Spin-stabilized GEO legacy & recent-retirement buses ---
    {
        "id": "goes_4_7",
        "label": "GOES-4–7",
        "fleet": "GOES",
        "operator": "NOAA / NASA (USA)",
        "bus": "Hughes HS-371",
        "stabilization": "spin",
        "orbit_regime": "GEO",
        "first_launch_year": 1980,
        "launch_mass_kg": 836.0,
        "dry_mass_kg": 399.0,
        "eol_power_w": 364.0,
        "design_life_yr": 7.0,
        "ch5_focus": False,
    },
    {
        "id": "gms_5",
        "label": "GMS-5",
        "fleet": "Himawari",
        "operator": "JMA / NASDA (Japan)",
        "bus": "Hughes HS-378 (HS-376 der.)",
        "stabilization": "spin",
        "orbit_regime": "GEO",
        "first_launch_year": 1995,
        "launch_mass_kg": 747.0,
        "dry_mass_kg": 344.0,
        "eol_power_w": 300.0,
        "design_life_yr": 5.0,
        "ch5_focus": False,
    },
    {
        "id": "fy_2g_2h",
        "label": "FY-2G/2H",
        "fleet": "Fengyun",
        "operator": "CMA / NSMC (China)",
        "bus": "SAST FY-2",
        "stabilization": "spin",
        "orbit_regime": "GEO",
        "first_launch_year": 2014,
        "launch_mass_kg": 1380.0,
        "dry_mass_kg": 680.0,
        "eol_power_w": 300.0,
        "design_life_yr": 4.0,
        "ch5_focus": True,
    },
    {
        "id": "msg_8_11",
        "label": "MSG (Met-8–11)",
        "fleet": "Meteosat",
        "operator": "EUMETSAT / ESA (Europe)",
        "bus": "Thales Alenia MSG",
        "stabilization": "spin",
        "orbit_regime": "GEO",
        "first_launch_year": 2002,
        "launch_mass_kg": 2040.0,
        "dry_mass_kg": 1040.0,
        "eol_power_w": 600.0,
        "design_life_yr": 7.0,
        "ch5_focus": False,
    },
    # --- Three-axis stabilized GEO buses (all 7 constellations) ---
    {
        "id": "goes_r",
        "label": "GOES-R (16–18)",
        "fleet": "GOES",
        "operator": "NOAA / NASA (USA)",
        "bus": "Lockheed Martin A2100A",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2016,
        "launch_mass_kg": 5192.0,
        "dry_mass_kg": 2857.0,
        "eol_power_w": 4128.0,
        "design_life_yr": 15.0,  # 10 yr operational + 5 yr on-orbit storage
        "ch5_focus": False,
    },
    {
        "id": "mtg_i1",
        "label": "MTG-I1/I2",
        "fleet": "Meteosat",
        "operator": "EUMETSAT / ESA (Europe)",
        "bus": "OHB SmallGEO-der. (TAS prime)",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2022,
        "launch_mass_kg": 3760.0,
        "dry_mass_kg": 1600.0,
        "eol_power_w": 2000.0,
        "design_life_yr": 8.5,
        "ch5_focus": False,
    },
    {
        "id": "himawari_8_9",
        "label": "Himawari-8/9",
        "fleet": "Himawari",
        "operator": "JMA (Japan)",
        "bus": "MELCO DS2000",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2014,
        "launch_mass_kg": 3500.0,
        "dry_mass_kg": 1300.0,
        "eol_power_w": 2600.0,
        "design_life_yr": 15.0,  # 15 yr bus life (8 yr payload design life)
        "ch5_focus": False,
    },
    {
        "id": "fy_4a_4c",
        "label": "FY-4A/4B/4C",
        "fleet": "Fengyun",
        "operator": "CMA / NSMC (China)",
        "bus": "SAST5000",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2016,
        "launch_mass_kg": 5400.0,
        "dry_mass_kg": None,  # Not disclosed uniformly across FY-4A/B/C in public primary docs
        "eol_power_w": 3200.0,
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
    {
        "id": "insat_1a_1d",
        "label": "INSAT-1A–1D",
        "fleet": "INSAT",
        "operator": "ISRO / IMD (India)",
        "bus": "Ford Aerospace INSAT-1",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 1982,
        "launch_mass_kg": 1152.0,
        "dry_mass_kg": 550.0,
        "eol_power_w": 930.0,  # 7-yr EOL spec per ISRO (BOL ~1,185-1,200 W)
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
    {
        "id": "kalpana_1",
        "label": "Kalpana-1",
        "fleet": "INSAT",
        "operator": "ISRO / IMD (India)",
        "bus": "ISRO I-1K",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2002,
        "launch_mass_kg": 1060.0,
        "dry_mass_kg": 495.0,
        "eol_power_w": 550.0,
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
    {
        "id": "insat_3d",
        "label": "INSAT-3D",
        "fleet": "INSAT",
        "operator": "ISRO / IMD (India)",
        "bus": "ISRO I-2K",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2013,
        "launch_mass_kg": 2060.0,
        "dry_mass_kg": 907.0,
        "eol_power_w": 1164.0,
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
    {
        "id": "insat_3dr",
        "label": "INSAT-3DR",
        "fleet": "INSAT",
        "operator": "ISRO / MoES / IMD (India)",
        "bus": "ISRO I-2K",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2016,
        "launch_mass_kg": 2211.0,
        "dry_mass_kg": 956.0,
        "eol_power_w": 1700.0,
        "design_life_yr": 10.0,
        "ch5_focus": True,
    },
    {
        "id": "insat_3ds",
        "label": "INSAT-3DS",
        "fleet": "INSAT",
        "operator": "ISRO / MoES / IMD (India)",
        "bus": "ISRO I-2K",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2024,
        "launch_mass_kg": 2275.0,
        "dry_mass_kg": 907.0,
        "eol_power_w": 1700.0,
        "design_life_yr": 10.0,
        "ch5_focus": True,
    },
    {
        "id": "coms_1",
        "label": "COMS-1",
        "fleet": "Cheollian",
        "operator": "KARI / KMA (Rep. of Korea)",
        "bus": "EADS Astrium Eurostar-3000",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2010,
        "launch_mass_kg": 2460.0,
        "dry_mass_kg": 1250.0,
        "eol_power_w": 2500.0,
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
    {
        "id": "gk_2a",
        "label": "GK-2A (Cheollian-2A)",
        "fleet": "Cheollian",
        "operator": "KMA / KARI (Rep. of Korea)",
        "bus": "KARI GK-2",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2018,
        "launch_mass_kg": 3507.0,
        "dry_mass_kg": None,
        "eol_power_w": 2620.0,
        "design_life_yr": 10.0,
        "ch5_focus": True,
    },
    {
        "id": "elektro_l_n1",
        "label": "Elektro-L No. 1–3",
        "fleet": "Elektro-L",
        "operator": "Roshydromet / Roscosmos (Russia)",
        "bus": "NPO Lavochkin Navigator",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2011,
        "launch_mass_kg": 1766.0,
        "dry_mass_kg": None,
        "eol_power_w": 1700.0,
        "design_life_yr": 10.0,
        "ch5_focus": True,
    },
    {
        "id": "elektro_l_n5",
        "label": "Elektro-L No. 4–5",
        "fleet": "Elektro-L",
        "operator": "Roshydromet / Roscosmos (Russia)",
        "bus": "NPO Lavochkin Navigator",
        "stabilization": "3-axis",
        "orbit_regime": "GEO",
        "first_launch_year": 2026,
        "launch_mass_kg": 2120.0,
        "dry_mass_kg": None,
        "eol_power_w": 1700.0,
        "design_life_yr": 10.0,
        "ch5_focus": True,
    },
    # --- HEO Molniya companion ---
    {
        "id": "arktika_m",
        "label": "Arktika-M No. 1–2",
        "fleet": "Elektro-L",
        "operator": "Roshydromet / Roscosmos (Russia)",
        "bus": "NPO Lavochkin Navigator-HEO",
        "stabilization": "3-axis",
        "orbit_regime": "HEO",
        "first_launch_year": 2021,
        "launch_mass_kg": 2100.0,
        "dry_mass_kg": None,
        "eol_power_w": 2000.0,  # Max bus load rating (per NPO Lavochkin; HEO companion excluded from GEO means)
        "design_life_yr": 7.0,
        "ch5_focus": True,
    },
]

FLEET_COLORS: dict[str, str] = {
    "GOES": "#0072B2",       # Blue
    "Meteosat": "#56B4E9",   # Sky blue
    "Himawari": "#009E73",   # Bluish green
    "Fengyun": "#D55E00",    # Vermilion
    "INSAT": "#E69F00",      # Orange
    "Cheollian": "#CC79A7",  # Reddish purple
    "Elektro-L": "#6E5494",  # Muted violet
}


def get_global_geo_bus_dataset(include_heo: bool = False) -> list[dict[str, Any]]:
    """Return a copy of the primary-source global weather-satellite bus catalog."""
    rows = [
        dict(row)
        for row in GLOBAL_BUS_CATALOG
        if include_heo or row["orbit_regime"] == "GEO"
    ]
    for row in rows:
        row["specific_power_w_kg"] = specific_power_w_per_kg(
            row["eol_power_w"], row["launch_mass_kg"]
        )
    return rows


def specific_power_w_per_kg(eol_power_w: float, launch_mass_kg: float) -> float:
    """Compute EOL electrical power per unit launch mass (W kg^-1)."""
    if launch_mass_kg <= 0.0:
        raise ValueError("launch_mass_kg must be positive")
    if eol_power_w < 0.0:
        raise ValueError("eol_power_w must be non-negative")
    return float(eol_power_w / launch_mass_kg)


def spin_vs_three_axis_power_ratio(area_factor: float = 1.0) -> float:
    """Geometric illumination ratio between a sun-tracking flat wing and a spinning drum.

    For equal total solar-cell surface area A = 2*pi*R*H, a spinning cylinder
    presents projected area 2*R*H = A / pi perpendicular to the Sun (ignoring
    seasonal solar declination cos(delta)), whereas a sun-tracking flat panel
    presents projected area A, yielding a geometric factor of pi (~3.14159).
    """
    if area_factor <= 0.0:
        raise ValueError("area_factor must be positive")
    return float(math.pi * area_factor)


def propellant_mass_fraction(launch_mass_kg: float, dry_mass_kg: float) -> float:
    """Compute propellant mass fraction (m_0 - m_dry) / m_0."""
    if launch_mass_kg <= 0.0 or dry_mass_kg <= 0.0 or dry_mass_kg >= launch_mass_kg:
        raise ValueError("Require 0 < dry_mass_kg < launch_mass_kg")
    return float((launch_mass_kg - dry_mass_kg) / launch_mass_kg)


def tsiolkovsky_delta_v_m_s(
    launch_mass_kg: float, dry_mass_kg: float, isp_s: float
) -> float:
    """Compute ideal rocket equation delta-v (m s^-1) from launch and dry mass."""
    if launch_mass_kg <= 0.0 or dry_mass_kg <= 0.0 or dry_mass_kg >= launch_mass_kg:
        raise ValueError("Require 0 < dry_mass_kg < launch_mass_kg")
    if isp_s <= 0.0:
        raise ValueError("isp_s must be positive")
    return float(isp_s * G0_M_S2 * math.log(launch_mass_kg / dry_mass_kg))


def summarize_by_stabilization(
    records: list[dict[str, Any]] | None = None,
) -> dict[str, dict[str, float]]:
    """Aggregate launch mass, EOL power, specific power, and design life by stabilization mode."""
    rows = records if records is not None else get_global_geo_bus_dataset(include_heo=False)
    summary: dict[str, dict[str, float]] = {}
    for mode in ("spin", "3-axis"):
        subset = [r for r in rows if r["stabilization"] == mode]
        masses = np.array([r["launch_mass_kg"] for r in subset], dtype=float)
        powers = np.array([r["eol_power_w"] for r in subset], dtype=float)
        spec_p = powers / masses
        lives = np.array([r["design_life_yr"] for r in subset], dtype=float)
        summary[mode] = {
            "count": float(len(subset)),
            "mean_launch_mass_kg": float(np.mean(masses)),
            "median_launch_mass_kg": float(np.median(masses)),
            "mean_eol_power_w": float(np.mean(powers)),
            "median_eol_power_w": float(np.median(powers)),
            "mean_specific_power_w_kg": float(np.mean(spec_p)),
            "mean_design_life_yr": float(np.mean(lives)),
        }
    return summary


def fleet_evolution_metrics(
    records: list[dict[str, Any]] | None = None,
) -> dict[str, dict[str, float]]:
    """Return peak GEO launch mass, EOL power, specific power, and design life per fleet."""
    rows = records if records is not None else get_global_geo_bus_dataset(include_heo=False)
    fleets = sorted({r["fleet"] for r in rows})
    out: dict[str, dict[str, float]] = {}
    for fl in fleets:
        sub = [r for r in rows if r["fleet"] == fl]
        latest = max(sub, key=lambda r: (r["first_launch_year"], r["launch_mass_kg"]))
        out[fl] = {
            "bus_count": float(len(sub)),
            "max_launch_mass_kg": float(max(r["launch_mass_kg"] for r in sub)),
            "max_eol_power_w": float(max(r["eol_power_w"] for r in sub)),
            "max_design_life_yr": float(max(r["design_life_yr"] for r in sub)),
            "latest_specific_power_w_kg": specific_power_w_per_kg(
                latest["eol_power_w"], latest["launch_mass_kg"]
            ),
        }
    return out


def generate_global_bus_figure(
    output_path: Path | str = Path("figures/fig05_global_geo_bus_comparison.png"),
) -> Path:
    """Create publication-grade 3-panel comparison figure of global GEO weather buses."""
    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    geo_rows = get_global_geo_bus_dataset(include_heo=False)
    all_rows = get_global_geo_bus_dataset(include_heo=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
        }
    )

    fig = plt.figure(figsize=(14.5, 9.2), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.34, wspace=0.26)
    ax_scatter = fig.add_subplot(gs[0, :])
    ax_power = fig.add_subplot(gs[1, 0])
    ax_life = fig.add_subplot(gs[1, 1])

    # -----------------------------------------------------------------------
    # Panel A: Launch Mass vs. EOL Solar-Array Power (Spin vs. 3-Axis)
    # -----------------------------------------------------------------------
    mass_grid = np.linspace(400, 6000, 200)
    for sp, ls, lbl_x, dy_lbl in [
        (0.25, ":", 5400, 55),
        (0.50, "--", 5400, 55),
        (0.75, "-.", 5450, 55),
        (1.00, ":", 3850, 65),
    ]:
        y_vals = sp * mass_grid
        ax_scatter.plot(mass_grid, y_vals, color="#999999", linestyle=ls, linewidth=0.9, zorder=1)
        y_lbl = sp * lbl_x
        if y_lbl <= 4400:
            ax_scatter.text(
                lbl_x,
                y_lbl + dy_lbl,
                f"{sp:.2f} W/kg",
                fontsize=7.8,
                color="#666666",
                ha="left",
                va="bottom",
                rotation=math.degrees(math.atan2(sp * 5500 / 4550, 1.0)) * 0.43,
            )

    # Shaded spin-stabilized cylindrical power ceiling band
    ax_scatter.axhspan(0, 680, color="#F2EFE9", alpha=0.75, zorder=0)
    ax_scatter.text(
        5850,
        110,
        "Spin-stabilized drum power ceiling (~300–600 W EOL; 1/π projected solar area)",
        fontsize=8.2,
        color="#5C5346",
        ha="right",
        va="bottom",
        style="italic",
    )

    # Evolutionary arrows linking spin/early-gen to modern 3-axis per fleet
    arrow_pairs = [
        ("goes_4_7", "goes_r"),
        ("gms_5", "himawari_8_9"),
        ("msg_8_11", "mtg_i1"),
        ("fy_2g_2h", "fy_4a_4c"),
        ("kalpana_1", "insat_3ds"),
        ("coms_1", "gk_2a"),
    ]
    by_id = {r["id"]: r for r in all_rows}
    for src_id, dst_id in arrow_pairs:
        s, d = by_id[src_id], by_id[dst_id]
        ax_scatter.annotate(
            "",
            xy=(d["launch_mass_kg"], d["eol_power_w"]),
            xytext=(s["launch_mass_kg"], s["eol_power_w"]),
            arrowprops=dict(
                arrowstyle="->,head_width=0.22,head_length=0.35",
                color=FLEET_COLORS[s["fleet"]],
                alpha=0.38,
                lw=1.25,
                shrinkA=7,
                shrinkB=8,
            ),
            zorder=2,
        )

    # Custom non-overlapping label offsets (dx_pt, dy_pt, ha)
    offsets: dict[str, tuple[float, float, str]] = {
        "goes_4_7": (8, -11, "left"),
        "gms_5": (-8, 12, "right"),
        "fy_2g_2h": (10, -10, "left"),
        "msg_8_11": (10, -3, "left"),
        "goes_r": (-12, 12, "right"),
        "mtg_i1": (10, -8, "left"),
        "himawari_8_9": (-10, -19, "right"),
        "fy_4a_4c": (-12, 11, "right"),
        "insat_1a_1d": (-10, 8, "right"),
        "kalpana_1": (10, 7, "left"),
        "insat_3d": (10, -10, "left"),
        "insat_3dr": (10, -24, "center"),
        "insat_3ds": (11, 8, "left"),
        "coms_1": (-10, 10, "right"),
        "gk_2a": (11, 11, "left"),
        "elektro_l_n1": (-10, 10, "right"),
        "elektro_l_n5": (-14, -18, "right"),
        "arktika_m": (-11, 10, "right"),
    }

    for r in all_rows:
        color = FLEET_COLORS[r["fleet"]]
        if r["orbit_regime"] == "HEO":
            marker, size, edge = "D", 76, "#222222"
        elif r["stabilization"] == "spin":
            marker, size, edge = "^", 92, "#222222"
        else:
            marker, size, edge = "o", 96, "#111111"

        zord = 5 if r["id"] == "himawari_8_9" else 4
        if r["id"] == "himawari_8_9":
            size = 46  # Concentric visibility over near-coincident GK-2A (3507 kg, 2620 W)

        lw = 1.6 if r["ch5_focus"] else 0.9
        ax_scatter.scatter(
            r["launch_mass_kg"],
            r["eol_power_w"],
            c=color,
            marker=marker,
            s=size,
            edgecolors=edge,
            linewidths=lw,
            zorder=zord,
        )
        dx, dy, ha = offsets[r["id"]]
        weight = "bold" if r["ch5_focus"] else "normal"
        ax_scatter.annotate(
            r["label"],
            xy=(r["launch_mass_kg"], r["eol_power_w"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.2,
            fontweight=weight,
            color="#1A1A1A",
            ha=ha,
            va="center",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.68),
            zorder=6,
        )

    ax_scatter.set_xlim(380, 5950)
    ax_scatter.set_ylim(0, 4550)
    ax_scatter.set_xlabel("Launch (Wet) Mass (kg)")
    ax_scatter.set_ylabel("EOL Solar-Array Power (W)")
    ax_scatter.set_title(
        "A. Launch Mass vs. EOL Solar Power Across All Seven Global GEO Weather Fleets (Spin vs. 3-Axis; Bold = Ch. 5 Focus)",
        loc="left",
        fontweight="bold",
    )
    ax_scatter.grid(True, linestyle=":", linewidth=0.5, alpha=0.55)

    # Legend for stabilization markers + fleet colors
    marker_handles = [
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#666666", markeredgecolor="#111111", markersize=8, label="Spin-stabilized (GEO)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666", markeredgecolor="#111111", markersize=8, label="3-axis stabilized (GEO)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#6E5494", markeredgecolor="#111111", markersize=7, label="3-axis HEO (Arktika-M)"),
    ]
    fleet_handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor=c, markersize=7.5, label=fl)
        for fl, c in FLEET_COLORS.items()
    ]
    leg1 = ax_scatter.legend(
        handles=marker_handles,
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        fontsize=8.0,
        title="Stabilization & Orbit",
        title_fontsize=8.2,
    )
    ax_scatter.add_artist(leg1)
    ax_scatter.legend(
        handles=fleet_handles,
        loc="upper left",
        bbox_to_anchor=(0.20, 1.0),
        ncol=4,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        fontsize=8.0,
        title="Constellation",
        title_fontsize=8.2,
    )

    # -----------------------------------------------------------------------
    # Panel B: EOL Solar-Array Power Across Representative Operational & Legacy Buses
    # -----------------------------------------------------------------------
    panel_b_ids = [
        "goes_r",
        "fy_4a_4c",
        "gk_2a",
        "himawari_8_9",
        "coms_1",
        "mtg_i1",
        "arktika_m",
        "insat_3ds",
        "elektro_l_n5",
        "insat_3d",
        "msg_8_11",
        "kalpana_1",
        "fy_2g_2h",
    ]
    pb_rows = [by_id[i] for i in panel_b_ids][::-1]
    y_pos = np.arange(len(pb_rows))
    bar_colors = [FLEET_COLORS[r["fleet"]] for r in pb_rows]
    hatches = ["//" if r["stabilization"] == "spin" else "" for r in pb_rows]

    bars = ax_power.barh(
        y_pos,
        [r["eol_power_w"] for r in pb_rows],
        color=bar_colors,
        edgecolor="#222222",
        linewidth=0.7,
        height=0.68,
    )
    for bar, h in zip(bars, hatches):
        if h:
            bar.set_hatch(h)

    for idx, r in enumerate(pb_rows):
        sp = r["specific_power_w_kg"]
        ax_power.text(
            r["eol_power_w"] + 65,
            idx,
            f"{int(r['eol_power_w']):,} W ({sp:.2f} W/kg)",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#1A1A1A",
        )

    ax_power.set_yticks(y_pos)
    ax_power.set_yticklabels(
        [f"{r['label']}{' [Spin]' if r['stabilization']=='spin' else ''}" for r in pb_rows],
        fontsize=8.3,
    )
    ax_power.set_xlim(0, 5850)
    ax_power.set_xlabel("EOL Solar-Array Power (W)")
    ax_power.set_title(
        "B. EOL Power & Specific Power (Hatched = Spin-Stabilized)",
        loc="left",
        fontweight="bold",
    )
    ax_power.grid(True, axis="x", linestyle=":", linewidth=0.5, alpha=0.55)

    # -----------------------------------------------------------------------
    # Panel C: Nominal Design Life Across Representative Buses (All 7 Fleets)
    # -----------------------------------------------------------------------
    pc_rows = sorted(
        [by_id[i] for i in panel_b_ids],
        key=lambda r: (r["design_life_yr"], r["eol_power_w"]),
    )
    y_pos_c = np.arange(len(pc_rows))
    bars_c = ax_life.barh(
        y_pos_c,
        [r["design_life_yr"] for r in pc_rows],
        color=[FLEET_COLORS[r["fleet"]] for r in pc_rows],
        edgecolor="#222222",
        linewidth=0.7,
        height=0.68,
    )
    for bar, r in zip(bars_c, pc_rows):
        if r["stabilization"] == "spin":
            bar.set_hatch("//")

    for idx, r in enumerate(pc_rows):
        note = ""
        if r["id"] == "goes_r":
            note = " (10 op + 5 stor.)"
        elif r["id"] == "himawari_8_9":
            note = " (bus; 8 payload)"
        ax_life.text(
            r["design_life_yr"] + 0.25,
            idx,
            f"{r['design_life_yr']:.1f} yr{note}".replace(".0 yr", " yr"),
            va="center",
            ha="left",
            fontsize=7.8,
            color="#1A1A1A",
        )

    ax_life.set_yticks(y_pos_c)
    ax_life.set_yticklabels([r["label"] for r in pc_rows], fontsize=8.3)
    ax_life.set_xlim(0, 22.5)
    ax_life.set_xlabel("Nominal Bus Design Life (years)")
    ax_life.set_title(
        "C. Nominal Spacecraft Design Lifetime Across Fleets",
        loc="left",
        fontweight="bold",
    )
    ax_life.grid(True, axis="x", linestyle=":", linewidth=0.5, alpha=0.55)

    fig.suptitle(
        "Global Geosynchronous Weather-Satellite Bus Architecture Comparison (7 GEO Constellations + Arktika-M HEO)",
        fontsize=12.5,
        fontweight="bold",
        y=0.975,
    )
    fig.text(
        0.5,
        0.012,
        "Sources: NOAA/NASA GOES-R, EUMETSAT/ESA MSG & MTG, JMA/MELCO Himawari-8/9, CMA/SAST FY-2 & FY-4, ISRO Kalpana-1 & INSAT-3D/3DR/3DS, "
        "KARI/KMA COMS-1 & GK-2A, Roscosmos/NPO Lavochkin Elektro-L & Arktika-M, and WMO OSCAR (2026 baseline).",
        ha="center",
        fontsize=7.8,
        color="#555555",
    )

    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate Chapter 5 global GEO bus comparison chart and summary metrics."
    )
    parser.add_argument(
        "--output",
        default="figures/fig05_global_geo_bus_comparison.png",
        help="Output figure PNG path",
    )
    args = parser.parse_args()

    out = generate_global_bus_figure(args.output)
    summary = summarize_by_stabilization()
    fleets = fleet_evolution_metrics()
    print(f"Generated {out}")
    print(f"Theoretical 3-axis/spin projected solar area ratio: {spin_vs_three_axis_power_ratio():.4f}")
    for mode, stats in summary.items():
        print(
            f"  {mode:6s} (n={int(stats['count'])}): mean mass={stats['mean_launch_mass_kg']:.1f} kg, "
            f"mean EOL power={stats['mean_eol_power_w']:.1f} W, "
            f"mean spec. power={stats['mean_specific_power_w_kg']:.3f} W/kg, "
            f"mean life={stats['mean_design_life_yr']:.2f} yr"
        )
    print(f"Fleets summarized ({len(fleets)}): {', '.join(sorted(fleets))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
