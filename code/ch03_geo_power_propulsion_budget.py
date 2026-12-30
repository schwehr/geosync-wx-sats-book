#!/usr/bin/env python3
"""Reproducible spacecraft power, battery, and propulsion budget models for Chapter 3.

Generates:
  - figures/fig03_geo_stationkeeping_power.png

All calculations execute completely offline using numpy and matplotlib and use
standard SI constants (g0 = 9.80665 m s^-2, S0 = 1361 W m^-2) and published
GOES bus/propulsion parameters.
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
# Fundamental Engineering Constants
# ---------------------------------------------------------------------------
G0_M_S2 = 9.80665          # Standard gravity (m s^-2)
SOLAR_CONSTANT_W_M2 = 1361.0  # Mean 1 AU total solar irradiance (W m^-2)
OBLIQUITY_DEG = 23.44      # Earth axial tilt / solstice worst-case sun angle (deg)
ECLIPSE_MAX_MIN = 71.5     # Peak GEO equinox penumbra-to-penumbra eclipse duration (min)

# Representative GOES generations for power & battery comparisons
# Sources: NASA/GSFC GOES I-M Databook, GOES-N Databook, NOAA GOES-R specifications
GOES_POWER_GENERATIONS: list[dict[str, float | str]] = [
    {
        "name": "GOES-4–7 (HS-376, Si / NiCd)",
        "short_name": "GOES-4–7\n(Si / NiCd)",
        "bol_power_w": 450.0,
        "annual_deg": 0.030,
        "eclipse_load_w": 320.0,
        "dod_max": 0.50,
        "specific_energy_wh_kg": 28.0,
        "design_life_yr": 7.0,
        "bus_voltage_v": 28.0,
    },
    {
        "name": "GOES-8–12 (FS-1300, Si / NiCd)",
        "short_name": "GOES-8–12\n(Si / NiCd)",
        "bol_power_w": 1350.0,
        "annual_deg": 0.028,
        "eclipse_load_w": 950.0,
        "dod_max": 0.55,
        "specific_energy_wh_kg": 30.0,
        "design_life_yr": 5.0,
        "bus_voltage_v": 42.0,
    },
    {
        "name": "GOES-13–15 (BSS-601, GaAs / NiH2)",
        "short_name": "GOES-13–15\n(GaAs / NiH2)",
        "bol_power_w": 2300.0,
        "annual_deg": 0.017,
        "eclipse_load_w": 1900.0,
        "dod_max": 0.65,
        "specific_energy_wh_kg": 50.0,
        "design_life_yr": 10.0,
        "bus_voltage_v": 42.0,
    },
    {
        "name": "GOES-16–19 (A2100, 3J-GaAs / Li-ion)",
        "short_name": "GOES-16–19\n(3J-GaAs / Li-ion)",
        "bol_power_w": 5100.0,
        "annual_deg": 0.014,
        "eclipse_load_w": 3800.0,
        "dod_max": 0.75,
        "specific_energy_wh_kg": 125.0,
        "design_life_yr": 15.0,
        "bus_voltage_v": 70.0,
    },
]


# ---------------------------------------------------------------------------
# 1. Solar Array Degradation & Sizing
# ---------------------------------------------------------------------------
def solar_array_power_curve(
    years: np.ndarray | float,
    bol_power_w: float,
    annual_degradation_rate: float,
) -> np.ndarray | float:
    """Compute GEO solar-array electrical power P(t) = P_BOL * (1 - d)^t in watts.

    Parameters
    ----------
    years : array-like or float
        Elapsed mission time on orbit in years (t >= 0).
    bol_power_w : float
        Beginning-of-life (BOL) array power output in watts.
    annual_degradation_rate : float
        Fractional annual power loss (e.g., 0.015 for 1.5% yr^-1).
    """
    if bol_power_w <= 0.0:
        raise ValueError("bol_power_w must be positive")
    if not (0.0 <= annual_degradation_rate < 1.0):
        raise ValueError("annual_degradation_rate must lie in [0, 1)")
    t = np.asarray(years, dtype=float)
    result = bol_power_w * np.power(1.0 - annual_degradation_rate, t)
    if np.ndim(years) == 0:
        return float(result)
    return result


def solar_array_area_m2(
    bol_power_w: float,
    cell_efficiency: float = 0.295,
    inherent_degradation: float = 0.77,
    sun_angle_deg: float = OBLIQUITY_DEG,
) -> float:
    """Compute required flat-wing solar-array area (m^2) at solstice incidence."""
    if bol_power_w <= 0.0 or not (0.0 < cell_efficiency <= 1.0):
        raise ValueError("bol_power_w and cell_efficiency must be valid positive numbers")
    p_per_m2 = (
        SOLAR_CONSTANT_W_M2
        * cell_efficiency
        * inherent_degradation
        * math.cos(math.radians(sun_angle_deg))
    )
    return float(bol_power_w / p_per_m2)


# ---------------------------------------------------------------------------
# 2. Equinox Eclipse Battery Sizing
# ---------------------------------------------------------------------------
def eclipse_battery_sizing(
    eclipse_load_w: float,
    eclipse_duration_min: float = ECLIPSE_MAX_MIN,
    dod_max: float = 0.75,
    bus_voltage_v: float = 70.0,
    discharge_efficiency: float = 0.90,
    specific_energy_wh_kg: float = 125.0,
) -> dict[str, float]:
    """Size a GEO spacecraft battery pack for peak equinox eclipse survival.

    Returns energy delivered during eclipse (Wh), required nameplate energy
    capacity (Wh), ampere-hour capacity (Ah), and estimated battery pack mass (kg).
    """
    if eclipse_load_w <= 0.0 or eclipse_duration_min <= 0.0:
        raise ValueError("eclipse_load_w and eclipse_duration_min must be positive")
    if not (0.0 < dod_max <= 1.0) or not (0.0 < discharge_efficiency <= 1.0):
        raise ValueError("dod_max and discharge_efficiency must lie in (0, 1]")
    if bus_voltage_v <= 0.0 or specific_energy_wh_kg <= 0.0:
        raise ValueError("bus_voltage_v and specific_energy_wh_kg must be positive")

    t_hr = eclipse_duration_min / 60.0
    delivered_wh = eclipse_load_w * t_hr
    nameplate_wh = delivered_wh / (discharge_efficiency * dod_max)
    capacity_ah = nameplate_wh / bus_voltage_v
    battery_mass_kg = nameplate_wh / specific_energy_wh_kg
    return {
        "eclipse_duration_hr": float(t_hr),
        "delivered_energy_wh": float(delivered_wh),
        "nameplate_energy_wh": float(nameplate_wh),
        "capacity_ah": float(capacity_ah),
        "battery_mass_kg": float(battery_mass_kg),
    }


# ---------------------------------------------------------------------------
# 3. Tsiolkovsky Rocket Equation & GEO Station-Keeping Budgets
# ---------------------------------------------------------------------------
def tsiolkovsky_propellant_fraction(
    delta_v_m_s: np.ndarray | float,
    isp_s: float,
) -> np.ndarray | float:
    """Compute propellant mass fraction m_p / m_0 = 1 - exp(-dv / (Isp * g0))."""
    if isp_s <= 0.0:
        raise ValueError("isp_s must be positive")
    dv = np.asarray(delta_v_m_s, dtype=float)
    if np.any(dv < 0.0):
        raise ValueError("delta_v_m_s must be non-negative")
    frac = 1.0 - np.exp(-dv / (isp_s * G0_M_S2))
    if np.ndim(delta_v_m_s) == 0:
        return float(frac)
    return frac


def geo_mission_delta_v_budget(
    mission_years: float,
    ns_dv_m_s_yr: float = 47.5,
    ew_dv_m_s_yr: float = 1.5,
    gto_apogee_dv_m_s: float = 1836.0,
    graveyard_dv_m_s: float = 11.0,
    margin_fraction: float = 0.05,
) -> dict[str, float]:
    """Compute itemized GEO velocity-increment (delta-v) budget in m s^-1."""
    if mission_years < 0.0:
        raise ValueError("mission_years must be non-negative")
    sk_ns = ns_dv_m_s_yr * mission_years
    sk_ew = ew_dv_m_s_yr * mission_years
    on_orbit_nominal = sk_ns + sk_ew + graveyard_dv_m_s
    on_orbit_with_margin = on_orbit_nominal * (1.0 + margin_fraction)
    total_nominal = gto_apogee_dv_m_s + on_orbit_nominal
    total_with_margin = gto_apogee_dv_m_s + on_orbit_with_margin
    return {
        "dv_gto_apogee_m_s": float(gto_apogee_dv_m_s),
        "dv_ns_sk_m_s": float(sk_ns),
        "dv_ew_sk_m_s": float(sk_ew),
        "dv_graveyard_m_s": float(graveyard_dv_m_s),
        "dv_on_orbit_m_s": float(on_orbit_with_margin),
        "dv_total_m_s": float(total_with_margin),
        "dv_total_nominal_m_s": float(total_nominal),
    }


def hybrid_propulsion_mass_fraction(
    mission_years: np.ndarray | float,
    gto_apogee_dv_m_s: float = 1836.0,
    ns_dv_m_s_yr: float = 47.5,
    ew_dv_m_s_yr: float = 1.5,
    graveyard_dv_m_s: float = 11.0,
    isp_chem_s: float = 320.0,
    isp_sk_s: float = 1600.0,
    sk_cosine_loss_factor: float = 1.12,
    margin_fraction: float = 0.05,
) -> dict[str, np.ndarray | float]:
    """Compute two-stage GEO propellant mass fraction (chemical GTO + on-orbit SK).

    Stage 1 (GTO->GEO orbit raising) uses chemical LAE with specific impulse isp_chem_s.
    Stage 2 (N-S/E-W station-keeping + IADC graveyard disposal) uses isp_sk_s,
    including finite-burn / cant-angle cosine penalty sk_cosine_loss_factor.
    """
    yrs = np.asarray(mission_years, dtype=float)
    dv_sk_total = (
        ((ns_dv_m_s_yr + ew_dv_m_s_yr) * yrs + graveyard_dv_m_s)
        * (1.0 + margin_fraction)
        * sk_cosine_loss_factor
    )
    # Mass ratios m_BOL / m_0 and m_dry / m_BOL
    mr_gto = math.exp(-gto_apogee_dv_m_s / (isp_chem_s * G0_M_S2))
    mr_sk = np.exp(-dv_sk_total / (isp_sk_s * G0_M_S2))
    total_dry_fraction = mr_gto * mr_sk
    total_prop_fraction = 1.0 - total_dry_fraction
    gto_prop_fraction = 1.0 - mr_gto
    sk_prop_fraction = mr_gto * (1.0 - mr_sk)

    if np.ndim(mission_years) == 0:
        return {
            "total_prop_fraction": float(total_prop_fraction),
            "gto_prop_fraction": float(gto_prop_fraction),
            "sk_prop_fraction": float(sk_prop_fraction),
            "dry_mass_fraction": float(total_dry_fraction),
        }
    return {
        "total_prop_fraction": total_prop_fraction,
        "gto_prop_fraction": np.full_like(yrs, gto_prop_fraction, dtype=float),
        "sk_prop_fraction": sk_prop_fraction,
        "dry_mass_fraction": total_dry_fraction,
    }


def all_electric_geo_propellant_fraction(
    mission_years: np.ndarray | float,
    gto_spiral_dv_m_s: float = 4200.0,
    ns_dv_m_s_yr: float = 47.5,
    ew_dv_m_s_yr: float = 1.5,
    graveyard_dv_m_s: float = 11.0,
    isp_ep_s: float = 1600.0,
    sk_cosine_loss_factor: float = 1.12,
    margin_fraction: float = 0.05,
) -> np.ndarray | float:
    """Compute propellant mass fraction for all-electric (Hall-thruster) GEO missions.

    Accounts for the higher low-thrust Edelbaum spiral transfer delta-v (~4,200 m/s
    from a 28.5 deg Cape Canaveral GTO vs 1,836 m/s impulsive Hohmann burn).
    """
    yrs = np.asarray(mission_years, dtype=float)
    dv_sk = (
        ((ns_dv_m_s_yr + ew_dv_m_s_yr) * yrs + graveyard_dv_m_s)
        * (1.0 + margin_fraction)
        * sk_cosine_loss_factor
    )
    dv_total = gto_spiral_dv_m_s + dv_sk
    return tsiolkovsky_propellant_fraction(dv_total, isp_s=isp_ep_s)


# ---------------------------------------------------------------------------
# 4. Publication-Quality Two-Panel Figure
# ---------------------------------------------------------------------------
def generate_figure(output_path: Path) -> None:
    """Generate two-panel Chapter 3 power/battery and propulsion trade figure."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    # Okabe-Ito colorblind-safe palette
    c_blue = "#0072B2"
    c_orange = "#D55E00"
    c_green = "#009E73"
    c_purple = "#CC79A7"
    c_sky = "#56B4E9"
    c_gray = "#555555"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=300)
    fig.subplots_adjust(left=0.065, right=0.975, top=0.87, bottom=0.14, wspace=0.28)

    # -----------------------------------------------------------------------
    # Panel (a): 15-Year Solar Array Degradation & 71.5-min Eclipse Battery Sizing
    # -----------------------------------------------------------------------
    years = np.linspace(0.0, 15.0, 151)
    colors = [c_gray, c_orange, c_blue, c_green]
    linestyles = [":", "-.", "--", "-"]

    for gen, col, ls in zip(GOES_POWER_GENERATIONS, colors, linestyles):
        p_curve = solar_array_power_curve(
            years, float(gen["bol_power_w"]), float(gen["annual_deg"])
        )
        p_eol = solar_array_power_curve(
            15.0, float(gen["bol_power_w"]), float(gen["annual_deg"])
        )
        batt = eclipse_battery_sizing(
            eclipse_load_w=float(gen["eclipse_load_w"]),
            eclipse_duration_min=ECLIPSE_MAX_MIN,
            dod_max=float(gen["dod_max"]),
            bus_voltage_v=float(gen["bus_voltage_v"]),
            specific_energy_wh_kg=float(gen["specific_energy_wh_kg"]),
        )
        lbl = (
            f"{gen['name']}\n"
            f"  15-yr EOL: {p_eol/1e3:.2f} kW | Batt: {batt['nameplate_energy_wh']/1e3:.2f} kWh "
            f"({batt['battery_mass_kg']:.0f} kg @ {int(float(gen['dod_max'])*100)}% DoD)"
        )
        ax1.plot(years, np.asarray(p_curve) / 1e3, color=col, linestyle=ls, linewidth=2.2, label=lbl)

        # Mark nominal design-life EOL with a filled marker
        dl = float(gen["design_life_yr"])
        p_dl = solar_array_power_curve(dl, float(gen["bol_power_w"]), float(gen["annual_deg"]))
        ax1.scatter([dl], [p_dl / 1e3], color=col, s=38, zorder=5, edgecolor="white", linewidth=0.7)

    # Annotate BOL -> EOL % retention for Si vs 3J-GaAs
    ax1.annotate(
        "3J-GaAs: ~81% power\nretained at 15 yr",
        xy=(15.0, 4.13),
        xytext=(10.2, 5.05),
        fontsize=8.0,
        color=c_green,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": c_green, "lw": 1.0},
    )
    ax1.annotate(
        "Design-life EOL\nmarkers (5–15 yr)",
        xy=(10.0, 1.94),
        xytext=(10.6, 2.55),
        fontsize=7.8,
        color=c_blue,
        arrowprops={"arrowstyle": "->", "color": c_blue, "lw": 0.9},
    )

    ax1.set_title("(a) GEO Solar-Array Degradation & 71.5-min Eclipse Battery Sizing", fontweight="bold", pad=10)
    ax1.set_xlabel("Mission Time on Orbit (years)")
    ax1.set_ylabel("Solar-Array Electrical Power (kW)")
    ax1.set_xlim(0.0, 15.6)
    ax1.set_ylim(0.0, 5.85)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(
        loc="center left",
        bbox_to_anchor=(0.015, 0.60),
        frameon=True,
        framealpha=0.95,
        fontsize=6.7,
        handlelength=2.1,
    )

    # -----------------------------------------------------------------------
    # Panel (b): Tsiolkovsky Propellant Mass Fraction vs. Mission Duration
    # -----------------------------------------------------------------------
    dur = np.linspace(0.0, 20.0, 201)

    # 1. Chemical Dual-Mode (LEROS-1c 324 s LAE + 225 s monoprop hydrazine SK; GOES-R class)
    chem_dual = hybrid_propulsion_mass_fraction(
        dur,
        gto_apogee_dv_m_s=1836.0,
        ns_dv_m_s_yr=47.5,
        ew_dv_m_s_yr=1.5,
        graveyard_dv_m_s=11.0,
        isp_chem_s=324.0,
        isp_sk_s=225.0,
        sk_cosine_loss_factor=1.05,
        margin_fraction=0.05,
    )
    # 2. Chemical Bipropellant throughout (315 s LAE + 290 s biprop SK; FS-1300 / BSS-601 class)
    chem_biprop = hybrid_propulsion_mass_fraction(
        dur,
        gto_apogee_dv_m_s=1836.0,
        ns_dv_m_s_yr=47.5,
        ew_dv_m_s_yr=1.5,
        graveyard_dv_m_s=11.0,
        isp_chem_s=315.0,
        isp_sk_s=290.0,
        sk_cosine_loss_factor=1.05,
        margin_fraction=0.05,
    )
    # 3. Hybrid Chemical GTO (320 s) + Hall Electric Propulsion SK (1,600 s; GeoXO LM 2100 class)
    hybrid_ep = hybrid_propulsion_mass_fraction(
        dur,
        gto_apogee_dv_m_s=1836.0,
        ns_dv_m_s_yr=47.5,
        ew_dv_m_s_yr=1.5,
        graveyard_dv_m_s=11.0,
        isp_chem_s=320.0,
        isp_sk_s=1600.0,
        sk_cosine_loss_factor=1.12,
        margin_fraction=0.05,
    )
    # 4. All-Electric Hall Propulsion (4,200 m/s low-thrust spiral GTO->GEO + 1,600 s SK)
    all_ep = all_electric_geo_propellant_fraction(
        dur,
        gto_spiral_dv_m_s=4200.0,
        ns_dv_m_s_yr=47.5,
        ew_dv_m_s_yr=1.5,
        graveyard_dv_m_s=11.0,
        isp_ep_s=1600.0,
        sk_cosine_loss_factor=1.12,
        margin_fraction=0.05,
    )
    # 5. Station-keeping + graveyard ONLY (excluding GTO), monoprop 225 s vs Hall EP 1,600 s
    sk_only_mono = tsiolkovsky_propellant_fraction(
        ((47.5 + 1.5) * dur + 11.0) * 1.05 * 1.05, isp_s=225.0
    )
    sk_only_ep = tsiolkovsky_propellant_fraction(
        ((47.5 + 1.5) * dur + 11.0) * 1.05 * 1.12, isp_s=1600.0
    )

    ax2.plot(
        dur, 100.0 * np.asarray(chem_dual["total_prop_fraction"]),
        color=c_orange, lw=2.3, ls="-",
        label="Chemical GTO (324 s) + Monoprop SK (225 s)",
    )
    ax2.plot(
        dur, 100.0 * np.asarray(chem_biprop["total_prop_fraction"]),
        color=c_purple, lw=2.0, ls="--",
        label="Chemical Biprop GTO (315 s) + Biprop SK (290 s)",
    )
    ax2.plot(
        dur, 100.0 * np.asarray(hybrid_ep["total_prop_fraction"]),
        color=c_blue, lw=2.3, ls="-",
        label="Hybrid: Chem GTO (320 s) + Hall EP SK (1,600 s)",
    )
    ax2.plot(
        dur, 100.0 * np.asarray(all_ep),
        color=c_green, lw=2.3, ls="-",
        label="All-Electric Hall (4.2 km/s spiral + 1,600 s SK)",
    )
    ax2.plot(
        dur, 100.0 * np.asarray(sk_only_mono),
        color=c_orange, lw=1.4, ls=":", alpha=0.85,
        label="On-orbit SK + graveyard only (Monoprop 225 s)",
    )
    ax2.plot(
        dur, 100.0 * np.asarray(sk_only_ep),
        color=c_sky, lw=1.6, ls=":",
        label="On-orbit SK + graveyard only (Hall EP 1,600 s)",
    )

    # Mark actual GOES-R Atlas V launch propellant fraction (~45.0%: 2,335 / 5,192 kg)
    goes16_prop_pct = 100.0 * (5192.0 - 2857.0) / 5192.0
    goes19_prop_pct = 100.0 * (5000.0 - 2925.0) / 5000.0
    ax2.scatter([15.0], [goes16_prop_pct], color=c_orange, marker="D", s=46, zorder=6, edgecolor="black", lw=0.7)
    ax2.scatter([15.0], [goes19_prop_pct], color=c_purple, marker="s", s=42, zorder=6, edgecolor="black", lw=0.7)
    ax2.annotate(
        f"GOES-16–18 (Atlas V)\n{goes16_prop_pct:.1f}% fuel (high-energy GTO)",
        xy=(15.0, goes16_prop_pct),
        xytext=(6.2, 39.0),
        fontsize=7.5,
        color="#8a3800",
        arrowprops={"arrowstyle": "->", "color": "#8a3800", "lw": 0.9},
    )
    ax2.annotate(
        f"GOES-19 (Falcon Heavy)\n{goes19_prop_pct:.1f}% fuel (higher GTO)",
        xy=(15.0, goes19_prop_pct),
        xytext=(7.2, 31.0),
        fontsize=7.5,
        color="#6a2550",
        arrowprops={"arrowstyle": "->", "color": "#6a2550", "lw": 0.9},
    )

    ax2.axvline(15.0, color="#888888", linestyle="--", linewidth=0.9, alpha=0.65)
    ax2.text(15.3, 70.0, "15-yr\nGEO\nlife", fontsize=7.6, color="#555555")

    ax2.set_title("(b) GEO Propellant Mass Fraction (28.5° GTO + 49 m/s/yr SK)", fontweight="bold", pad=10)
    ax2.set_xlabel("On-Orbit Station-Keeping Duration (years)")
    ax2.set_ylabel("Propellant Mass Fraction $m_p / m_0$ (%)")
    ax2.set_xlim(0.0, 20.0)
    ax2.set_ylim(0.0, 79.0)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.9)

    fig.suptitle(
        "Geostationary Weather Satellite Bus Sizing: Electrical Power, Eclipse Storage, and Propulsion Trades",
        fontsize=11.5,
        fontweight="bold",
        y=0.96,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Chapter 3 bus sizing figure and metrics")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("figures/fig03_geo_stationkeeping_power.png"),
        help="Output PNG path",
    )
    args = parser.parse_args()

    print("=== Chapter 3 GEO Bus Power & Battery Summary (71.5 min Eclipse) ===")
    for gen in GOES_POWER_GENERATIONS:
        eol_dl = solar_array_power_curve(
            float(gen["design_life_yr"]), float(gen["bol_power_w"]), float(gen["annual_deg"])
        )
        eol_15 = solar_array_power_curve(15.0, float(gen["bol_power_w"]), float(gen["annual_deg"]))
        batt = eclipse_battery_sizing(
            eclipse_load_w=float(gen["eclipse_load_w"]),
            eclipse_duration_min=ECLIPSE_MAX_MIN,
            dod_max=float(gen["dod_max"]),
            bus_voltage_v=float(gen["bus_voltage_v"]),
            specific_energy_wh_kg=float(gen["specific_energy_wh_kg"]),
        )
        print(
            f"  {gen['name']:40s} | BOL={gen['bol_power_w']:5.0f} W | "
            f"EOL({int(float(gen['design_life_yr'])):2d}y)={eol_dl:5.0f} W | "
            f"EOL(15y)={eol_15:5.0f} W | Batt={batt['nameplate_energy_wh']:6.0f} Wh "
            f"({batt['capacity_ah']:5.1f} Ah, {batt['battery_mass_kg']:5.1f} kg)"
        )

    print("\n=== Chapter 3 15-Year GEO Propulsion Mass Fractions (Cape Canaveral GTO) ===")
    bud = geo_mission_delta_v_budget(15.0)
    print(f"  15-yr delta-v budget: GTO={bud['dv_gto_apogee_m_s']:.1f} m/s, "
          f"NS={bud['dv_ns_sk_m_s']:.1f} m/s, EW={bud['dv_ew_sk_m_s']:.1f} m/s, "
          f"GY={bud['dv_graveyard_m_s']:.1f} m/s, On-orbit(+5%)={bud['dv_on_orbit_m_s']:.1f} m/s, "
          f"Total={bud['dv_total_m_s']:.1f} m/s")
    for label, isp_c, isp_s, cos_f in [
        ("Dual-mode Chem (324 s LAE + 225 s mono SK)", 324.0, 225.0, 1.05),
        ("Biprop Chem (315 s LAE + 290 s biprop SK)", 315.0, 290.0, 1.05),
        ("Hybrid Chem+Hall EP (320 s LAE + 1600 s EP)", 320.0, 1600.0, 1.12),
    ]:
        res = hybrid_propulsion_mass_fraction(
            15.0, isp_chem_s=isp_c, isp_sk_s=isp_s, sk_cosine_loss_factor=cos_f
        )
        print(
            f"  {label:46s} | Total={100*res['total_prop_fraction']:5.2f}% "
            f"(GTO={100*res['gto_prop_fraction']:5.2f}%, SK={100*res['sk_prop_fraction']:5.2f}%)"
        )
    all_ep_15 = all_electric_geo_propellant_fraction(15.0)
    print(f"  {'All-Electric Hall (4.2 km/s spiral + 1600 s)':46s} | Total={100*all_ep_15:5.2f}%")

    generate_figure(args.output)
    print(f"\nSaved figure -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
