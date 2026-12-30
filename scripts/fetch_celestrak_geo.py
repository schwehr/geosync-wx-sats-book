#!/usr/bin/env python3
"""Fetch and archive live CelesTrak SATCAT + GP/TLE snapshots for historical GEO weather satellites."""

from __future__ import annotations

import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
SATCAT_OUT = DATA_DIR / "satcat_geo_weather.json"
TLE_OUT = DATA_DIR / "tle_geo_weather.txt"

UA = {"User-Agent": "geosync-weather-sats/1.0 (https://celestrak.org/ citation)"}

# Query prefixes covering all 7 GEO weather families + ATS/SMS precursors + Arktika-M HEO
SATCAT_QUERIES: list[tuple[str, str]] = [
    ("ATS", "GOES"),
    ("SMS", "GOES"),
    ("GOES", "GOES"),
    ("METEOSAT", "Meteosat"),
    ("MSG-", "Meteosat"),
    ("MTG-", "Meteosat"),
    ("GMS", "Himawari"),
    ("MTSAT", "Himawari"),
    ("HIMAWARI", "Himawari"),
    ("FENGYUN 2", "Fengyun"),
    ("FENGYUN 4", "Fengyun"),
    ("FY-2", "Fengyun"),
    ("FY-4", "Fengyun"),
    ("INSAT", "INSAT"),
    ("KALPANA", "INSAT"),
    ("METSAT", "INSAT"),
    ("COMS", "Cheollian"),
    ("GEO-KOMPSAT", "Cheollian"),
    ("GK-2", "Cheollian"),
    ("CHEOLLIAN", "Cheollian"),
    ("GOMS", "Elektro-L"),
    ("ELEKTRO-L", "Elektro-L"),
    ("ELECTRO-L", "Elektro-L"),
    ("ARKTIKA-M", "Arktika-M (HEO)"),
]

# Strictly exclude non-weather / unrelated substring matches returned by CelesTrak NAME search
EXCLUDE_NAME_RE = re.compile(
    r"(?:SATCOM|STARCOM|KOMPSAT-?[12356]|GEO-KOMPSAT-?1?\b(?!.*2)|"
    r"INSAT[- ]?(?:4[A-Z]|2DT|3A\b(?<!3A)|GSAT|CMS|EDUSAT|HAM)|"
    r"TSAT|CATSAT|LIGHTSAT|NATS|RATS|OATS|BATS|FLAT|SMST|EGOES|"
    r"FENGYUN[- ]?[13]|GOMS-?R\b|GMS[- ]?[A-Z]{2,}|DEB\b|R/B\b|AKM\b)",
    re.I,
)

# Allow-list for exact INSAT meteorological units (avoid pure comms INSAT-4A/B/CR etc.)
INSAT_MET_RE = re.compile(
    r"(?:INSAT[- ]?(?:1[ABCD]|2[ABE]|3[ABCDER]|3DR|3DS|3S)\b|KALPANA|METSAT)",
    re.I,
)

# Exact meteorological allow-check per family for clean curation
FAMILY_MATCH_RE: dict[str, re.Pattern[str]] = {
    "GOES": re.compile(r"^(?:ATS[- ]?[1-6]\b|SMS[- ]?[12]\b|GOES[- ]?\d+\b)", re.I),
    "Meteosat": re.compile(r"^(?:METEOSAT[- ]?\d+\b|MSG[- ]?[1-4]\b|MTG[- ]?[IS]\d+\b)", re.I),
    "Himawari": re.compile(r"^(?:GMS[- ]?[1-5]\b|MTSAT[- ]?(?:1R?|2)\b|HIMAWARI[- ]?\d+\b)", re.I),
    "Fengyun": re.compile(r"^(?:FENGYUN[- ]?[24][A-H]?\b|FY[- ]?[24][A-H]?\b)", re.I),
    "INSAT": re.compile(r"^(?:INSAT[- ]?(?:1[ABCD]|2[ABE]|3[ABCDER]|3DR|3DS|3S)\b|KALPANA[- ]?1\b|METSAT)", re.I),
    "Cheollian": re.compile(r"^(?:COMS[- ]?1?\b|GEO-KOMPSAT[- ]?2[AB]\b|GK[- ]?2[AB]\b|CHEOLLIAN[- ]?2?[AB]?\b)", re.I),
    "Elektro-L": re.compile(r"^(?:GOMS(?:\s*\d+|\s*\(ELEKTRO\))?\b|ELEKTRO[- ]?L\b|ELECTRO[- ]?L\b)", re.I),
    "Arktika-M (HEO)": re.compile(r"^ARKTIKA[- ]?M\b", re.I),
}


def fetch_text(url: str, timeout: int = 25) -> str:
    last_exc: Exception | None = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:  # noqa: BLE001
            last_exc = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_exc}")


def fetch_json(url: str) -> list[dict]:
    txt = fetch_text(url).strip()
    if not txt or txt.startswith("No SATCAT"):
        return []
    return json.loads(txt)


def parse_3le(raw: str) -> dict[int, tuple[str, str, str]]:
    lines = [ln.rstrip("\r\n") for ln in raw.splitlines() if ln.strip()]
    out: dict[int, tuple[str, str, str]] = {}
    i = 0
    while i + 2 < len(lines):
        name, l1, l2 = lines[i], lines[i + 1], lines[i + 2]
        if l1.startswith("1 ") and l2.startswith("2 "):
            try:
                catnr = int(l1[2:7].strip())
                out[catnr] = (name.strip(), l1.strip(), l2.strip())
            except ValueError:
                pass
            i += 3
        else:
            i += 1
    return out


def main() -> int:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    fetched_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    records_by_catnr: dict[int, dict] = {}
    query_stats: dict[str, int] = {}

    for prefix, family in SATCAT_QUERIES:
        url = (
            "https://celestrak.org/satcat/records.php?NAME="
            + urllib.parse.quote(prefix)
            + "&FORMAT=json"
        )
        time.sleep(0.25)
        try:
            rows = fetch_json(url)
        except Exception as exc:  # noqa: BLE001
            print(f"[WARN] Query {prefix!r} failed: {exc}", file=sys.stderr)
            query_stats[prefix] = -1
            continue
        query_stats[prefix] = len(rows)
        pat = FAMILY_MATCH_RE[family]
        for row in rows:
            if row.get("OBJECT_TYPE") != "PAY":
                continue
            name = (row.get("OBJECT_NAME") or "").strip()
            catnr = int(row["NORAD_CAT_ID"])
            if not pat.search(name):
                continue
            # Extra INSAT hygiene: exclude pure-comms 2C/2D/2E? Wait: INSAT-2E carried VHRR+CCD!
            # Exclude INSAT-4*, GSAT*, and debris/rocket bodies (already filtered by PAY).
            if family == "INSAT" and re.search(r"INSAT[- ]?2[CD]\b", name, re.I):
                continue
            if family == "GOES" and "GOES" not in name.upper() and "SMS" not in name.upper() and not re.match(r"^ATS[- ]?[1-6]\b", name, re.I):
                continue
            # Avoid matching unrelated COMS/GEO-KOMPSAT-1 etc.
            if catnr not in records_by_catnr:
                rec = dict(row)
                rec["FAMILY"] = family
                records_by_catnr[catnr] = rec

    # Supplemental INTDES records for renamed/unindexed historical GEO weather satellites
    SUPPLEMENTAL_INTDES: list[tuple[str, str]] = [
        ("1988-051A", "Meteosat"),   # METEOSAT-P2 (Meteosat-3)
        ("1994-069A", "Elektro-L"),  # ELEKTRO (GOMS 1)
        ("2006-018A", "GOES"),       # EWS-G1 (GOES 13)
        ("2009-033A", "GOES"),       # EWS-G3 (GOES 14)
        ("2010-008A", "GOES"),       # EWS-G2 (GOES 15)
    ]
    for intdes, family in SUPPLEMENTAL_INTDES:
        time.sleep(0.2)
        rows = fetch_json(f"https://celestrak.org/satcat/records.php?INTDES={intdes}&FORMAT=json")
        for row in rows:
            if row.get("OBJECT_TYPE") == "PAY":
                catnr = int(row["NORAD_CAT_ID"])
                if catnr not in records_by_catnr:
                    rec = dict(row)
                    rec["FAMILY"] = family
                    records_by_catnr[catnr] = rec

    # Sort chronologically by launch date, then NORAD ID
    records = sorted(
        records_by_catnr.values(),
        key=lambda r: (r.get("LAUNCH_DATE") or "9999-99-99", int(r["NORAD_CAT_ID"])),
    )
    catnrs = [int(r["NORAD_CAT_ID"]) for r in records]
    print(f"Collected {len(records)} unique meteorological payload SATCAT records.")

    # Fetch live GP/TLEs from weather + geo groups first
    tle_map: dict[int, tuple[str, str, str]] = {}
    for grp in ("weather", "geo", "active"):
        url = f"https://celestrak.org/NORAD/elements/gp.php?GROUP={grp}&FORMAT=tle"
        time.sleep(0.3)
        try:
            parsed = parse_3le(fetch_text(url, timeout=30))
            tle_map.update(parsed)
            print(f"  Loaded {len(parsed)} TLEs from GROUP={grp}")
        except Exception as exc:  # noqa: BLE001
            print(f"  [WARN] GROUP={grp} failed: {exc}", file=sys.stderr)

    # Filter TLEs strictly to our catalog NORAD IDs, and try individual CATNR lookups for missing active ones
    catalog_tles: dict[int, tuple[str, str, str]] = {}
    for r in records:
        catnr = int(r["NORAD_CAT_ID"])
        if catnr in tle_map:
            catalog_tles[catnr] = tle_map[catnr]
        elif not r.get("DECAY_DATE"):
            # Probe per-CATNR gently (skip obviously decayed / lost early satellites? Try only recent >=2000)
            ld = r.get("LAUNCH_DATE") or ""
            if ld >= "2000-01-01":
                time.sleep(0.15)
                try:
                    t = parse_3le(
                        fetch_text(
                            f"https://celestrak.org/NORAD/elements/gp.php?CATNR={catnr}&FORMAT=tle",
                            timeout=15,
                        )
                    )
                    if catnr in t:
                        catalog_tles[catnr] = t[catnr]
                except Exception:  # noqa: BLE001
                    pass

    # Annotate SATCAT records with whether live TLE is present
    for r in records:
        r["HAS_LIVE_TLE"] = int(r["NORAD_CAT_ID"]) in catalog_tles

    family_counts = Counter(r["FAMILY"] for r in records)
    tle_family_counts = Counter(r["FAMILY"] for r in records if r["HAS_LIVE_TLE"])

    payload = {
        "source": "CelesTrak SATCAT & GP/TLE (https://celestrak.org/)",
        "fetched_utc": fetched_utc,
        "total_records": len(records),
        "total_with_live_tle": len(catalog_tles),
        "family_counts": dict(sorted(family_counts.items())),
        "tle_family_counts": dict(sorted(tle_family_counts.items())),
        "records": records,
    }
    SATCAT_OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    # Write 3-line TLE file ordered chronologically matching SATCAT
    tle_lines: list[str] = []
    for r in records:
        catnr = int(r["NORAD_CAT_ID"])
        if catnr in catalog_tles:
            name, l1, l2 = catalog_tles[catnr]
            tle_lines.extend([name, l1, l2])
    TLE_OUT.write_text("\n".join(tle_lines) + "\n", encoding="utf-8")

    print("\nSummary by family (SATCAT total / with live TLE):")
    for fam in sorted(family_counts):
        print(f"  {fam:18s}: {family_counts[fam]:3d} / {tle_family_counts.get(fam, 0):3d}")
    print(f"\nWrote {SATCAT_OUT} and {TLE_OUT}")

    # Spot-check key 2026 spacecraft
    names_upper = [r["OBJECT_NAME"].upper() for r in records]
    for check in ("GOES 19", "GOES 18", "METEOSAT-12", "METEOSAT-13", "MTG", "HIMAWARI-9", "FENGYUN 4C", "INSAT-3DS", "GEO-KOMPSAT-2A", "ELEKTRO-L 5", "ARKTIKA-M"):
        hits = [r["OBJECT_NAME"] for r in records if check in r["OBJECT_NAME"].upper()]
        print(f"  Check {check:15s}: {hits}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
