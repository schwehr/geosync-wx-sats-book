#!/usr/bin/env python3
"""Reproducible orbital catalog analysis and visualization for Appendix B.

Reads:
  - data/satcat_geo_weather.json (87 historical meteorological satellite records)
  - data/tle_geo_weather.txt     (47 live 2026 CelesTrak 3LE orbital records)

Generates:
  - figures/figB_geo_constellation_timeline_and_slots.png

Executes completely offline using Python standard library, numpy, and matplotlib.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
from collections import Counter
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Fundamental Geodetic & Astrodynamics Constants (WGS 84 / IERS / IADC 2021)
# ---------------------------------------------------------------------------
MU_EARTH_KM3_S2 = 398_600.4418           # km^3 s^-2 (WGS 84 GM_earth)
R_EARTH_EQ_KM = 6_378.137                # km (WGS 84 equatorial radius)
OMEGA_EARTH_RAD_S = 7.2921158553e-5      # rad s^-1 (IERS nominal sidereal rate)
SIDEREAL_DAY_S = 2.0 * math.pi / OMEGA_EARTH_RAD_S  # 86164.09053 s
N_SIDEREAL_REV_DAY = 86_400.0 / SIDEREAL_DAY_S      # 1.00273790935 rev day^-1
R_GEO_KM = (MU_EARTH_KM3_S2 / (OMEGA_EARTH_RAD_S ** 2)) ** (1.0 / 3.0)  # 42164.170 km
H_GEO_KM = R_GEO_KM - R_EARTH_EQ_KM      # 35786.033 km

IADC_PROTECTED_HALF_WIDTH_KM = 200.0     # km (+/- 200 km GEO protected shell)
IADC_MIN_PERIGEE_OFFSET_KM = 235.0       # km (IADC base perigee floor above GEO)
IADC_MAX_DISPOSAL_ECC = 0.003            # dimensionless (IADC disposal eccentricity cap)

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SATCAT_PATH = ROOT / "data" / "satcat_geo_weather.json"
DEFAULT_TLE_PATH = ROOT / "data" / "tle_geo_weather.txt"
DEFAULT_FIG_PATH = ROOT / "figures" / "figB_geo_constellation_timeline_and_slots.png"

FAMILY_ORDER: tuple[str, ...] = (
    "GOES",
    "Meteosat",
    "Himawari",
    "Fengyun",
    "INSAT",
    "Cheollian",
    "Elektro-L",
    "Arktika-M (HEO)",
)

# Colorblind-safe Okabe-Ito-derived palette across the 8 catalog families
FAMILY_COLORS: dict[str, str] = {
    "GOES": "#0072B2",            # deep blue
    "Meteosat": "#009E73",        # bluish green
    "Himawari": "#D55E00",        # vermillion
    "Fengyun": "#CC79A7",         # reddish purple
    "INSAT": "#E69F00",           # orange / amber
    "Cheollian": "#56B4E9",       # sky blue
    "Elektro-L": "#8C564B",       # brown
    "Arktika-M (HEO)": "#333333", # dark charcoal
}

OPS_STATUS_LEGEND: dict[str, str] = {
    "+": "Operational",
    "-": "Nonoperational",
    "P": "Partially Operational",
    "B": "Backup/Standby",
    "S": "Spare",
    "X": "Extended Mission",
    "D": "Decayed/Deorbited",
    "?": "Unknown",
    "": "Unspecified (blank in CelesTrak SATCAT)",
}

LAUNCH_SITE_NAMES: dict[str, str] = {
    "AFETR": "Cape Canaveral / Eastern Range, USA",
    "FRGUI": "Guiana Space Centre, Kourou, French Guiana",
    "XICLF": "Xichang Satellite Launch Center, China",
    "TANSC": "Tanegashima Space Center, Japan",
    "TYMSC": "Baikonur Cosmodrome (Tyuratam), Kazakhstan",
    "SRILR": "Satish Dhawan Space Centre, Sriharikota, India",
}

# Alpha-5 alphabet for 6-digit NORAD IDs 100000..339999 (omits 'I' and 'O')
_ALPHA5_LETTERS = "ABCDEFGHJKLMNPQRSTUVWXYZ"


# ---------------------------------------------------------------------------
# 1. Alpha-5 NORAD Catalog Encoding & TLE Checksum Utilities
# ---------------------------------------------------------------------------
def encode_alpha5_norad(catnr: int) -> str:
    """Encode a NORAD catalog number (1..339999) into a 5-char TLE field.

    Numbers 1..99999 use zero-padded 5-digit decimal strings; numbers
    100000..339999 map the leading two digits (10..33) to A..Z excluding I/O.
    """
    if not isinstance(catnr, int) or catnr < 1 or catnr > 339_999:
        raise ValueError(f"NORAD catalog number out of Alpha-5 range [1, 339999]: {catnr!r}")
    if catnr <= 99_999:
        return f"{catnr:05d}"
    prefix_idx = (catnr // 10_000) - 10
    suffix = catnr % 10_000
    return f"{_ALPHA5_LETTERS[prefix_idx]}{suffix:04d}"


def decode_alpha5_norad(code: str) -> int:
    """Decode a 5-character numeric or Alpha-5 NORAD catalog field to int."""
    s = code.strip().upper()
    if not s or len(s) > 5:
        raise ValueError(f"Invalid NORAD TLE field: {code!r}")
    if s[0].isdigit():
        val = int(s)
        if val < 1:
            raise ValueError(f"Invalid NORAD catalog number: {code!r}")
        return val
    if len(s) != 5 or s[0] not in _ALPHA5_LETTERS or not s[1:].isdigit():
        raise ValueError(f"Invalid Alpha-5 NORAD code: {code!r}")
    prefix = _ALPHA5_LETTERS.index(s[0]) + 10
    return prefix * 10_000 + int(s[1:])


def tle_line_checksum(line: str) -> int:
    """Compute standard NORAD TLE modulo-10 checksum over columns 0..67."""
    if len(line) < 68:
        raise ValueError(f"TLE line shorter than 68 characters: {len(line)}")
    total = 0
    for ch in line[:68]:
        if ch.isdigit():
            total += int(ch)
        elif ch == "-":
            total += 1
    return total % 10


# ---------------------------------------------------------------------------
# 2. Time, Sidereal Angle, and Orbital Regime Classification
# ---------------------------------------------------------------------------
def tle_epoch_to_jd(epoch_yr2: int, epoch_day: float) -> float:
    """Convert TLE 2-digit year and fractional day-of-year to Julian Date (UTC)."""
    year = 2000 + epoch_yr2 if epoch_yr2 < 57 else 1900 + epoch_yr2
    # Gregorian calendar Julian Date at Jan 1, 00:00:00 UTC of `year`
    y = year - 1
    m = 13
    a_term = y // 100
    b_term = 2 - a_term + (a_term // 4)
    jd_jan1 = int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + 1 + b_term - 1524.5
    return float(jd_jan1 + (epoch_day - 1.0))


def tle_epoch_to_iso(epoch_yr2: int, epoch_day: float) -> str:
    """Convert TLE 2-digit year and fractional day-of-year to ISO-8601 UTC string."""
    year = 2000 + epoch_yr2 if epoch_yr2 < 57 else 1900 + epoch_yr2
    base = dt.datetime(year, 1, 1, tzinfo=dt.timezone.utc)
    stamp = base + dt.timedelta(days=epoch_day - 1.0)
    return stamp.strftime("%Y-%m-%dT%H:%M:%SZ")


def gmst_deg_from_jd(jd: float) -> float:
    """Compute Greenwich Mean Sidereal Time (degrees in [0, 360)) from Julian Date.

    Uses the IAU-1982 / Vallado cubic polynomial in Julian centuries from J2000.0.
    """
    t_ut1 = (jd - 2_451_545.0) / 36_525.0
    gmst_sec = (
        67_310.54841
        + (876_600.0 * 3_600.0 + 8_640_184.812866) * t_ut1
        + 0.093104 * (t_ut1 ** 2)
        - 6.2e-6 * (t_ut1 ** 3)
    )
    return float((gmst_sec / 240.0) % 360.0)


def classify_orbital_regime(
    mean_motion_rev_day: float,
    inclination_deg: float,
    eccentricity: float,
    delta_h_mean_km: float,
    delta_h_perigee_km: float,
) -> str:
    """Classify a cataloged weather satellite into its dynamical orbital regime."""
    if mean_motion_rev_day > 1.5 and eccentricity > 0.5:
        return "Molniya HEO"
    if delta_h_perigee_km >= IADC_MIN_PERIGEE_OFFSET_KM and eccentricity <= IADC_MAX_DISPOSAL_ECC:
        return "IADC Graveyard"
    if abs(delta_h_mean_km) <= 20.0 and inclination_deg <= 1.0:
        return "Equatorial GEO"
    if abs(delta_h_mean_km) <= 20.0:
        return "Inclined GEO / Storage"
    return "Sub-IADC Disposal / Drift"


# ---------------------------------------------------------------------------
# 3. Catalog Loaders, TLE Parser, and Forensics
# ---------------------------------------------------------------------------
def load_satcat_catalog(path: Path | str | None = None) -> dict[str, Any]:
    """Load the archived CelesTrak SATCAT JSON snapshot."""
    target = Path(path) if path is not None else DEFAULT_SATCAT_PATH
    data = json.loads(target.read_text(encoding="utf-8"))
    if "records" not in data or not isinstance(data["records"], list):
        raise ValueError(f"Malformed SATCAT JSON at {target}: missing 'records' list")
    return data


def parse_tle_records(
    path: Path | str | None = None,
    satcat_records: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Parse 3-line TLE file and compute Keplerian, drift, and IADC disposal metrics."""
    target = Path(path) if path is not None else DEFAULT_TLE_PATH
    lines = [ln.strip() for ln in target.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) % 3 != 0:
        raise ValueError(f"Expected 3LE triplets in {target}, got {len(lines)} non-empty lines")

    sat_lookup: dict[int, dict[str, Any]] = {}
    if satcat_records is not None:
        sat_lookup = {int(r["NORAD_CAT_ID"]): r for r in satcat_records}

    parsed: list[dict[str, Any]] = []
    for idx in range(0, len(lines), 3):
        name, l1, l2 = lines[idx], lines[idx + 1], lines[idx + 2]
        if not (l1.startswith("1 ") and l2.startswith("2 ")):
            raise ValueError(f"Malformed TLE triplet at record {idx // 3}: {name!r}")

        # Verify checksums on both lines
        c1_exp, c2_exp = int(l1[68]), int(l2[68])
        if tle_line_checksum(l1) != c1_exp or tle_line_checksum(l2) != c2_exp:
            raise ValueError(f"TLE checksum mismatch for {name!r}")

        catnr = decode_alpha5_norad(l1[2:7])
        intdes_short = l1[9:17].strip()
        epoch_yr2 = int(l1[18:20])
        epoch_day = float(l1[20:32])
        epoch_jd = tle_epoch_to_jd(epoch_yr2, epoch_day)
        epoch_iso = tle_epoch_to_iso(epoch_yr2, epoch_day)

        inc_deg = float(l2[8:16])
        raan_deg = float(l2[17:25])
        ecc = float("0." + l2[26:33].strip())
        argp_deg = float(l2[34:42])
        ma_deg = float(l2[43:51])
        mm_rev_day = float(l2[52:63])
        rev_num = int(l2[63:68].strip())

        n_rad_s = mm_rev_day * 2.0 * math.pi / 86_400.0
        a_km = (MU_EARTH_KM3_S2 / (n_rad_s ** 2)) ** (1.0 / 3.0)
        period_min = 1_440.0 / mm_rev_day
        mean_alt_km = a_km - R_EARTH_EQ_KM
        apogee_km = a_km * (1.0 + ecc) - R_EARTH_EQ_KM
        perigee_km = a_km * (1.0 - ecc) - R_EARTH_EQ_KM
        dh_mean = mean_alt_km - H_GEO_KM
        dh_per = perigee_km - H_GEO_KM
        dh_apo = apogee_km - H_GEO_KM
        drift_deg_day = (mm_rev_day - N_SIDEREAL_REV_DAY) * 360.0

        regime = classify_orbital_regime(mm_rev_day, inc_deg, ecc, dh_mean, dh_per)
        if regime == "Molniya HEO":
            subsat_lon: float | None = None
        else:
            gmst = gmst_deg_from_jd(epoch_jd)
            # Mean sub-satellite longitude at epoch (wrapped to [-180, +180] deg E)
            subsat_lon = ((raan_deg + argp_deg + ma_deg - gmst + 180.0) % 360.0) - 180.0

        sat_meta = sat_lookup.get(catnr, {})
        parsed.append(
            {
                "norad_cat_id": catnr,
                "name": name,
                "intdes_tle": intdes_short,
                "object_id": sat_meta.get("OBJECT_ID", ""),
                "family": sat_meta.get("FAMILY", "Unknown"),
                "ops_status_code": sat_meta.get("OPS_STATUS_CODE", "?"),
                "launch_date": sat_meta.get("LAUNCH_DATE", ""),
                "epoch_year": 2000 + epoch_yr2 if epoch_yr2 < 57 else 1900 + epoch_yr2,
                "epoch_day": epoch_day,
                "epoch_jd": epoch_jd,
                "epoch_utc_iso": epoch_iso,
                "inclination_deg": inc_deg,
                "raan_deg": raan_deg,
                "eccentricity": ecc,
                "arg_perigee_deg": argp_deg,
                "mean_anomaly_deg": ma_deg,
                "mean_motion_rev_day": mm_rev_day,
                "rev_at_epoch": rev_num,
                "period_min": period_min,
                "semi_major_axis_km": a_km,
                "mean_altitude_km": mean_alt_km,
                "apogee_km": apogee_km,
                "perigee_km": perigee_km,
                "delta_h_mean_km": dh_mean,
                "delta_h_perigee_km": dh_per,
                "delta_h_apogee_km": dh_apo,
                "drift_rate_deg_day": drift_deg_day,
                "epoch_subsat_lon_deg": subsat_lon,
                "orbital_regime": regime,
            }
        )
    return parsed


def summarize_catalog_by_family(
    satcat_records: list[dict[str, Any]],
    tle_records: list[dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    """Aggregate SATCAT and live TLE statistics for each of the 8 catalog families."""
    tle_by_fam: dict[str, list[dict[str, Any]]] = {}
    for t in tle_records:
        tle_by_fam.setdefault(t["family"], []).append(t)

    summary: dict[str, dict[str, Any]] = {}
    for fam in FAMILY_ORDER:
        recs = [r for r in satcat_records if r["FAMILY"] == fam]
        tles = tle_by_fam.get(fam, [])
        ops_counts = Counter(r.get("OPS_STATUS_CODE", "") for r in recs)
        regime_counts = Counter(t["orbital_regime"] for t in tles)
        years = [int(r["LAUNCH_DATE"][:4]) for r in recs if r.get("LAUNCH_DATE")]
        summary[fam] = {
            "total": len(recs),
            "live_tle": len(tles),
            "operational_plus": ops_counts.get("+", 0),
            "backup_B": ops_counts.get("B", 0),
            "retired_minus": ops_counts.get("-", 0),
            "decayed_D": ops_counts.get("D", 0),
            "blank_status": ops_counts.get("", 0),
            "first_launch_year": min(years) if years else None,
            "latest_launch_year": max(years) if years else None,
            "regimes": dict(regime_counts),
        }
    return summary


def detect_status_orbit_discrepancies(
    satcat_records: list[dict[str, Any]],
    tle_records: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Identify mismatches between CelesTrak SATCAT metadata and live orbital mechanics."""
    tle_by_id = {t["norad_cat_id"]: t for t in tle_records}
    findings: list[dict[str, Any]] = []

    for r in satcat_records:
        catnr = int(r["NORAD_CAT_ID"])
        name = r["OBJECT_NAME"]
        ops = r.get("OPS_STATUS_CODE", "")
        tle = tle_by_id.get(catnr)

        if ops == "":
            findings.append(
                {
                    "norad_cat_id": catnr,
                    "name": name,
                    "category": "blank_ops_status",
                    "detail": "Blank OPS_STATUS_CODE in CelesTrak SATCAT despite retired status.",
                }
            )
        if catnr >= 100_000 and not r.get("HAS_LIVE_TLE", False):
            findings.append(
                {
                    "norad_cat_id": catnr,
                    "name": name,
                    "category": "alpha5_tle_unavailable",
                    "detail": (
                        f"6-digit NORAD ID {catnr} (Alpha-5 {encode_alpha5_norad(catnr)}) "
                        "exceeds legacy 5-digit TLE limit; requires CCSDS OMM JSON/XML/CSV."
                    ),
                }
            )
        if tle is not None:
            if ops == "+" and tle["orbital_regime"] in {"IADC Graveyard", "Sub-IADC Disposal / Drift"}:
                findings.append(
                    {
                        "norad_cat_id": catnr,
                        "name": name,
                        "category": "stale_operational_flag",
                        "detail": (
                            f"Flagged '+' (Operational) in SATCAT, but live TLE shows "
                            f"{tle['orbital_regime']} (dh={tle['delta_h_mean_km']:+.1f} km, "
                            f"drift={tle['drift_rate_deg_day']:+.2f} deg/day)."
                        ),
                    }
                )
            if (
                tle["orbital_regime"] == "Sub-IADC Disposal / Drift"
                and tle["eccentricity"] > IADC_MAX_DISPOSAL_ECC
            ):
                findings.append(
                    {
                        "norad_cat_id": catnr,
                        "name": name,
                        "category": "eccentric_disposal_orbit",
                        "detail": (
                            f"Eccentricity e={tle['eccentricity']:.5f} exceeds IADC 0.003 cap; "
                            f"perigee ({tle['delta_h_perigee_km']:+.1f} km) dips inside +200 km shell."
                        ),
                    }
                )
    return findings


# ---------------------------------------------------------------------------
# 4. Publication Figure Generation
# ---------------------------------------------------------------------------
def _launch_date_to_decimal_year(date_str: str) -> float:
    year, month, day = (int(p) for p in date_str.split("-"))
    d0 = dt.date(year, 1, 1)
    d1 = dt.date(year + 1, 1, 1)
    cur = dt.date(year, month, day)
    return year + (cur - d0).days / (d1 - d0).days


def generate_figure(
    satcat_records: list[dict[str, Any]],
    tle_records: list[dict[str, Any]],
    out_path: Path | str = DEFAULT_FIG_PATH,
) -> Path:
    """Create 2-panel publication figure: (a) 1966-2026 launch timeline & (b) 2026 graveyard status."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
        }
    )

    fig, (ax1, ax2) = plt.subplots(
        2,
        1,
        figsize=(12.2, 10.6),
        gridspec_kw={"height_ratios": [1.0, 1.25], "hspace": 0.30},
    )

    # -----------------------------------------------------------------------
    # Panel (a): Historical Launch Timeline (1966-2026) Across 8 Families
    # -----------------------------------------------------------------------
    y_positions = {fam: len(FAMILY_ORDER) - 1 - idx for idx, fam in enumerate(FAMILY_ORDER)}
    fam_totals = Counter(r["FAMILY"] for r in satcat_records)
    fam_tles = Counter(r["FAMILY"] for r in satcat_records if r.get("HAS_LIVE_TLE"))

    # Horizontal swimlanes
    for fam, y in y_positions.items():
        ax1.axhline(y, color="#E0E4EA", lw=1.0, zorder=1)
        if y % 2 == 0:
            ax1.axhspan(y - 0.42, y + 0.42, color="#F7F9FC", zorder=0)

    # Mark major launch failures absent from SATCAT
    launch_failures = [
        (1986.34, "GOES-G\n(1986)", 0.0),
        (1999.87, "MTSAT-1\n(1999)", 0.0),
        (2021.61, "EOS-03\n(2021)", 0.0),
    ]
    for f_yr, f_lbl, _ in launch_failures:
        ax1.axvline(f_yr, color="#C62828", ls=":", lw=1.0, alpha=0.65, zorder=1)
        ax1.text(
            f_yr,
            len(FAMILY_ORDER) - 0.32,
            f_lbl,
            color="#B71C1C",
            fontsize=7.8,
            ha="center",
            va="bottom",
            fontweight="bold",
        )

    # Plot all 87 spacecraft (with tiny deterministic y-jitter if two launches in same family < 0.7 yr apart)
    by_fam_sorted: dict[str, list[dict[str, Any]]] = {f: [] for f in FAMILY_ORDER}
    for r in satcat_records:
        by_fam_sorted[r["FAMILY"]].append(r)

    for fam, recs in by_fam_sorted.items():
        y0 = y_positions[fam]
        col = FAMILY_COLORS[fam]
        prev_x = -999.0
        jitter_sign = 1
        for r in sorted(recs, key=lambda item: item["LAUNCH_DATE"]):
            x = _launch_date_to_decimal_year(r["LAUNCH_DATE"])
            if abs(x - prev_x) < 0.85:
                y = y0 + 0.14 * jitter_sign
                jitter_sign *= -1
            else:
                y = y0
                jitter_sign = 1
            prev_x = x

            ops = r.get("OPS_STATUS_CODE", "")
            catnr = int(r["NORAD_CAT_ID"])
            if ops == "D":
                ax1.scatter(x, y, marker="X", s=62, color="#C62828", edgecolor="white", lw=0.6, zorder=5)
            elif catnr >= 100_000:
                ax1.scatter(x, y, marker="*", s=135, color=col, edgecolor="#111111", lw=0.8, zorder=6)
            elif ops == "+":
                ax1.scatter(x, y, marker="o", s=54, color=col, edgecolor="#111111", lw=0.7, zorder=4)
            elif ops == "B":
                ax1.scatter(x, y, marker="D", s=46, color=col, edgecolor="#111111", lw=0.7, zorder=4)
            else:
                ax1.scatter(x, y, marker="o", s=42, facecolor="white", edgecolor=col, lw=1.4, zorder=3)

    # Selective, non-overlapping milestone callouts in Panel (a)
    a_callouts = [
        (1966.93, y_positions["GOES"], "ATS-1 (1966)", (1968.8, y_positions["GOES"] - 0.52)),
        (1975.79, y_positions["GOES"], "GOES-1 (1975)", (1977.6, y_positions["GOES"] - 0.52)),
        (2024.48, y_positions["GOES"], "GOES-19", (2024.2, y_positions["GOES"] - 0.50)),
        (2026.65, y_positions["Meteosat"], "MTG-I2 (#100530)", (2021.8, y_positions["Meteosat"] - 0.48)),
        (2025.98, y_positions["Fengyun"], "FY-4C", (2023.0, y_positions["Fengyun"] - 0.46)),
        (2026.12, y_positions["Elektro-L"], "Elektro-L 5", (2021.4, y_positions["Elektro-L"] - 0.45)),
    ]
    for tx, ty, label, (lx, ly) in a_callouts:
        ax1.annotate(
            label,
            xy=(tx, ty),
            xytext=(lx, ly),
            fontsize=7.6,
            color="#222222",
            ha="center",
            va="center",
            arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.7, "shrinkA": 2, "shrinkB": 4},
            zorder=7,
        )

    ax1.set_yticks([y_positions[f] for f in FAMILY_ORDER])
    ax1.set_yticklabels(
        [f"{f}  ({fam_totals[f]} / {fam_tles[f]} TLE)" for f in FAMILY_ORDER],
        fontweight="bold",
    )
    ax1.set_xlim(1964.5, 2028.2)
    ax1.set_ylim(-0.65, len(FAMILY_ORDER) + 0.15)
    ax1.set_xlabel("Launch Year (UTC)")
    ax1.set_title(
        "(a) Historical Meteorological Satellite Catalog (87 SATCAT Spacecraft, 1966–2026) and Non-Orbit Launch Failures",
        fontweight="bold",
        pad=14,
        loc="left",
    )
    ax1.grid(axis="x", ls="--", alpha=0.35, color="#999999")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Legend for Panel (a) marker semantics
    leg_a = [
        mlines.Line2D([], [], color="#333333", marker="o", ls="None", ms=6.5, label="Operational (+)"),
        mlines.Line2D([], [], color="#333333", marker="D", ls="None", ms=6.0, label="Backup/Standby (B)"),
        mlines.Line2D([], [], color="#333333", marker="o", mfc="white", mew=1.4, ls="None", ms=6.0, label="Retired (- / blank)"),
        mlines.Line2D([], [], color="#C62828", marker="X", ls="None", ms=7.0, label="Decayed LEO (D: ATS-2/4)"),
        mlines.Line2D([], [], color="#009E73", marker="*", mec="#111111", ls="None", ms=9.5, label="6-Digit Alpha-5 ID (MTG-I2)"),
    ]
    ax1.legend(
        handles=leg_a,
        loc="lower left",
        ncol=2,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        framealpha=0.95,
    )

    # -----------------------------------------------------------------------
    # Panel (b): Live 2026 Inclination vs. Altitude Offset (45 GEO TLEs)
    # -----------------------------------------------------------------------
    geo_tles = [t for t in tle_records if t["orbital_regime"] != "Molniya HEO"]
    heo_tles = [t for t in tle_records if t["orbital_regime"] == "Molniya HEO"]

    # Background IADC zones
    ax2.axvspan(-200.0, 200.0, color="#E3F2FD", alpha=0.60, zorder=0)
    ax2.axvspan(235.0, 770.0, color="#FFF3E0", alpha=0.55, zorder=0)
    ax2.axvline(0.0, color="#1565C0", ls="-", lw=1.0, alpha=0.65, zorder=1)
    ax2.axvline(200.0, color="#546E7A", ls=":", lw=1.0, alpha=0.75, zorder=1)
    ax2.axvline(-200.0, color="#546E7A", ls=":", lw=1.0, alpha=0.75, zorder=1)
    ax2.axvline(235.0, color="#B71C1C", ls="--", lw=1.3, alpha=0.85, zorder=2)

    # Zone headers at top of Panel (b)
    ax2.text(
        0.0,
        15.75,
        r"IADC GEO Protected Shell ($h_{\mathrm{GEO}} \pm 200\;\mathrm{km}$)",
        ha="center",
        va="top",
        fontsize=8.5,
        color="#0D47A1",
        fontweight="bold",
    )
    ax2.text(
        505.0,
        15.75,
        r"IADC Graveyard Disposal Zone (Perigee $\geq +235\;\mathrm{km},\;e \leq 0.003$)",
        ha="center",
        va="top",
        fontsize=8.5,
        color="#BF360C",
        fontweight="bold",
    )
    ax2.text(244.0, 0.25, "+235 km\nIADC floor", ha="left", va="bottom", fontsize=7.6, color="#B71C1C", fontweight="bold")

    # Plot each GEO TLE with horizontal [perigee, apogee] excursion bar
    for t in geo_tles:
        col = FAMILY_COLORS[t["family"]]
        dh = t["delta_h_mean_km"]
        dper = t["delta_h_perigee_km"]
        dapo = t["delta_h_apogee_km"]
        inc = t["inclination_deg"]
        ops = t["ops_status_code"]

        # Apogee-perigee excursion bar
        ax2.plot([dper, dapo], [inc, inc], color=col, lw=1.7, alpha=0.8, zorder=3)
        if ops == "+":
            ax2.scatter(dh, inc, marker="o", s=54, color=col, edgecolor="#111111", lw=0.75, zorder=5)
        elif ops == "B":
            ax2.scatter(dh, inc, marker="D", s=46, color=col, edgecolor="#111111", lw=0.75, zorder=5)
        else:
            ax2.scatter(dh, inc, marker="o", s=46, facecolor="white", edgecolor=col, lw=1.5, zorder=4)

    # Curated non-overlapping labels for key spacecraft in Panel (b)
    tle_by_id = {t["norad_cat_id"]: t for t in geo_tles}
    b_labels: list[tuple[int, str, tuple[float, float], str]] = [
        (27951, "INSAT-3E\n(sub-sync)", (-150.0, 12.1), "center"),
        (37344, "Elektro-L 1\n(failed 2016)", (48.0, 11.1), "left"),
        (28912, "Meteosat-9\n(IODC 45.5°E)", (-75.0, 8.75), "right"),
        (41105, "Elektro-L 2", (-75.0, 7.20), "right"),
        (38552, "Meteosat-10", (-75.0, 5.15), "right"),
        (40732, "Meteosat-11 / FY-2H", (-75.0, 3.65), "right"),
        (39216, "INSAT-3D / EWS-G2,3", (-75.0, 2.35), "right"),
        (43226, "GOES-17 (B)", (-75.0, 1.15), "right"),
        (41882, "FY-4A* (drift)", (169.0, 1.20), "center"),
        (29155, "EWS-G1 (GOES-13)\ne=0.0061", (565.0, 4.00), "center"),
        (36744, "COMS-1", (438.0, 5.35), "left"),
        (40367, "FY-2G* / Himawari-7", (450.0, 6.60), "left"),
        (38049, "FY-2F", (435.0, 8.05), "left"),
        (27298, "INSAT-3C", (265.0, 7.35), "center"),
        (27714, "INSAT-3A", (125.0, 7.90), "center"),
        (26108, "INSAT-3B", (175.0, 12.65), "center"),
        (26382, "FY-2B", (88.0, 14.35), "left"),
        (28622, "Himawari-6 / FY-2E", (475.0, 9.85), "left"),
        (29640, "FY-2D", (645.0, 10.25), "left"),
        (27509, "Meteosat-8", (692.0, 12.80), "center"),
        (28451, "FY-2C", (655.0, 14.15), "left"),
        (27525, "Kalpana-1", (518.0, 14.35), "right"),
        (26352, "GOES-11 & 12", (345.0, 13.85), "center"),
    ]
    for catnr, text, (lx, ly), ha in b_labels:
        t = tle_by_id[catnr]
        ax2.annotate(
            text,
            xy=(t["delta_h_mean_km"], t["inclination_deg"]),
            xytext=(lx, ly),
            fontsize=7.5,
            color="#1F2933",
            ha=ha,
            va="center",
            arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.65, "shrinkA": 2, "shrinkB": 4},
            zorder=7,
        )

    # Active equatorial cluster annotation
    ax2.annotate(
        "16 Station-Kept Equatorial GEO\n(i ≤ 0.81°: GOES-16/18/19, MTG-I1/S1,\nHimawari-8/9, FY-4B/C, INSAT-3DR/3DS,\nGK-2A/2B, Elektro-L 3/4/5)",
        xy=(0.5, 0.25),
        xytext=(-245.0, -0.55),
        fontsize=7.4,
        color="#0D47A1",
        ha="left",
        va="top",
        bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": "#90CAF9", "alpha": 0.95},
        arrowprops={"arrowstyle": "->", "color": "#1565C0", "lw": 0.8, "connectionstyle": "arc3,rad=0.15"},
        zorder=8,
    )

    # Note box for the 2 Molniya HEO spacecraft (off-scale) + stale-flag footnote
    heo_summary = (
        f"Off-scale Molniya HEO ({len(heo_tles)} TLEs):\n"
        f"• Arktika-M 1: i={heo_tles[0]['inclination_deg']:.2f}°, "
        f"{heo_tles[0]['perigee_km']:.0f}–{heo_tles[0]['apogee_km']:,.0f} km\n"
        f"• Arktika-M 2: i={heo_tles[1]['inclination_deg']:.2f}°, "
        f"{heo_tles[1]['perigee_km']:.0f}–{heo_tles[1]['apogee_km']:,.0f} km\n"
        "* SATCAT status '+' stale vs. live drift orbit."
    )
    ax2.text(
        755.0,
        0.25,
        heo_summary,
        fontsize=7.4,
        ha="right",
        va="bottom",
        color="#222222",
        bbox={"boxstyle": "round,pad=0.35", "fc": "white", "ec": "#B0BEC5", "alpha": 0.95},
        zorder=8,
    )

    ax2.set_xlim(-255.0, 770.0)
    ax2.set_ylim(-2.9, 16.2)
    ax2.set_xlabel(r"Altitude Offset Relative to Nominal GEO, $\Delta h = h - 35{,}786.0\;\mathrm{km}$ (horizontal bars = perigee to apogee)")
    ax2.set_ylabel("Orbital Inclination, $i$ (deg)")
    ax2.set_title(
        "(b) Live December 30, 2026 TLE Orbital State: Inclination Precession vs. IADC Graveyard Disposal (45 GEO + 2 HEO)",
        fontweight="bold",
        pad=10,
        loc="left",
    )
    ax2.grid(True, ls="--", alpha=0.32, color="#999999")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Family color legend along bottom of figure
    fam_handles = [
        mpatches.Patch(facecolor=FAMILY_COLORS[f], edgecolor="#222222", lw=0.6, label=f)
        for f in FAMILY_ORDER
    ]
    fig.legend(
        handles=fam_handles,
        loc="lower center",
        ncol=4,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        bbox_to_anchor=(0.5, 0.005),
    )

    fig.subplots_adjust(left=0.175, right=0.98, top=0.945, bottom=0.105)
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# 5. CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze CelesTrak GEO weather satellite catalog and TLEs")
    parser.add_argument("--satcat", type=Path, default=DEFAULT_SATCAT_PATH, help="Path to satcat_geo_weather.json")
    parser.add_argument("--tle", type=Path, default=DEFAULT_TLE_PATH, help="Path to tle_geo_weather.txt")
    parser.add_argument("--figure-out", type=Path, default=DEFAULT_FIG_PATH, help="Output PNG figure path")
    parser.add_argument("--no-figure", action="store_true", help="Skip figure rendering")
    args = parser.parse_args()

    satcat = load_satcat_catalog(args.satcat)
    records = satcat["records"]
    tles = parse_tle_records(args.tle, records)
    summary = summarize_catalog_by_family(records, tles)
    discrepancies = detect_status_orbit_discrepancies(records, tles)

    print(f"CelesTrak Snapshot UTC : {satcat['fetched_utc']}")
    print(f"Total SATCAT Payloads  : {len(records)}  |  Live 3LE Records: {len(tles)}")
    print(f"Reference GEO Altitude : {H_GEO_KM:.2f} km (r_GEO = {R_GEO_KM:.2f} km)")
    print("\nFamily Summary (Total / Live TLE / + / B / - / D / Blank):")
    for fam in FAMILY_ORDER:
        s = summary[fam]
        print(
            f"  {fam:16s}: {s['total']:2d} / {s['live_tle']:2d} | "
            f"+={s['operational_plus']:2d} B={s['backup_B']} -={s['retired_minus']:2d} "
            f"D={s['decayed_D']} ''={s['blank_status']}"
        )

    regimes = Counter(t["orbital_regime"] for t in tles)
    print("\nLive TLE Orbital Regimes:")
    for reg, cnt in sorted(regimes.items()):
        print(f"  {reg:28s}: {cnt:2d}")

    print(f"\nDetected Metadata / Orbit Discrepancies ({len(discrepancies)}):")
    for d in discrepancies:
        print(f"  [{d['category']}] {d['norad_cat_id']} {d['name']}: {d['detail']}")

    if not args.no_figure:
        out_path = generate_figure(records, tles, args.figure_out)
        print(f"\nSaved publication figure: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
