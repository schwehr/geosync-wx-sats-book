#!/usr/bin/env python3
"""Fetch NASA GCMD KMS CSV snapshots, build data/gcmd/index.json, and audit GEO coverage."""

from __future__ import annotations

import csv
import datetime
import io
import json
import re
import sys
import urllib.request
from pathlib import Path

BASE_URL = "https://cmr.earthdata.nasa.gov/kms/concepts/concept_scheme/{scheme}?format=csv"
SCHEMES = [
    "sciencekeywords",
    "platforms",
    "instruments",
    "providers",
    "projects",
    "locations",
    "horizontalresolutionrange",
    "temporalresolutionrange",
    "ProjectionName",
    "DataFormat",
    "rucontenttype",
]

HEADERS = {"User-Agent": "geosync-weather-sats-book/1.0 (academic reference verifier)"}


def fetch_csv(scheme: str) -> str:
    url = BASE_URL.format(scheme=scheme)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_kms_csv(text: str) -> tuple[dict[str, str], list[str], list[dict[str, str]]]:
    lines = text.splitlines()
    if len(lines) < 2:
        raise ValueError("KMS CSV response too short")
    # First row is metadata key/value header
    meta_reader = csv.reader(io.StringIO(lines[0]))
    meta_row = next(meta_reader, [])
    meta: dict[str, str] = {}
    for item in meta_row:
        if ":" in item:
            k, v = item.split(":", 1)
            meta[k.strip()] = v.strip()

    reader = csv.DictReader(io.StringIO("\n".join(lines[1:])))
    fieldnames = list(reader.fieldnames or [])
    rows = list(reader)
    return meta, fieldnames, rows


def build_index(out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    fetch_ts = datetime.datetime.now(datetime.timezone.utc).replace(
        microsecond=0
    ).isoformat().replace("+00:00", "Z")

    index_schemes: dict[str, dict[str, dict[str, str]]] = {}
    scheme_meta: dict[str, dict] = {}
    keyword_version = None

    for scheme in SCHEMES:
        print(f"Fetching GCMD KMS scheme: {scheme} ...", flush=True)
        raw = fetch_csv(scheme)
        csv_path = out_dir / f"{scheme}.csv"
        csv_path.write_text(raw, encoding="utf-8")

        meta, fieldnames, rows = parse_kms_csv(raw)
        if not keyword_version and "Keyword Version" in meta:
            keyword_version = meta["Keyword Version"]

        uuid_col = next((c for c in fieldnames if c.lower() == "uuid"), None)
        if not uuid_col:
            raise ValueError(f"Scheme {scheme}: no UUID column found in {fieldnames}")

        non_uuid_cols = [c for c in fieldnames if c != uuid_col]
        entries: dict[str, dict[str, str]] = {}
        for row in rows:
            uid = (row.get(uuid_col) or "").strip()
            if not uid:
                continue
            parts = [(row.get(c) or "").strip() for c in non_uuid_cols]
            non_empty = [p for p in parts if p]
            short_name = ""
            long_name = ""
            if "Short_Name" in row:
                short_name = (row.get("Short_Name") or "").strip()
            if "Long_Name" in row:
                long_name = (row.get("Long_Name") or "").strip()

            # Build readable label & full path
            if short_name:
                label = short_name
            elif non_empty:
                label = non_empty[-1]
            else:
                label = uid

            # Exclude Long_Name duplication from hierarchy path when Short_Name is present
            path_parts = []
            for c in non_uuid_cols:
                val = (row.get(c) or "").strip()
                if not val:
                    continue
                if c == "Long_Name" and short_name:
                    continue
                path_parts.append(val)
            full_path = " > ".join(path_parts) if path_parts else label

            entries[uid] = {
                "label": label,
                "short_name": short_name,
                "long_name": long_name,
                "full_path": full_path,
            }

        index_schemes[scheme] = entries
        scheme_meta[scheme] = {
            "count": len(entries),
            "headers": fieldnames,
            "meta": meta,
        }
        print(f"  -> {len(entries)} concepts ({meta.get('Keyword Version', '?')})")

    payload = {
        "keyword_version": keyword_version or "unknown",
        "fetch_timestamp": fetch_ts,
        "viewer_base": "https://gkv-keyword.earthdatacloud.nasa.gov/scheme",
        "source_api": "https://cmr.earthdata.nasa.gov/kms/concepts/concept_scheme/{scheme}?format=csv",
        "scheme_meta": scheme_meta,
        "schemes": index_schemes,
    }
    index_path = out_dir / "index.json"
    index_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {index_path} ({sum(len(v) for v in index_schemes.values())} total concepts)")
    return payload


def audit_geo_coverage(payload: dict) -> dict:
    """Audit KMS snapshot for GEO weather defects and missing platforms/instruments/etc."""
    schemes = payload["schemes"]
    defects: list[dict] = []

    # Scan for non-ASCII dashes, leading/trailing whitespace in short_name/long_name
    for scheme in ("platforms", "instruments", "providers", "ProjectionName", "DataFormat"):
        for uid, entry in schemes.get(scheme, {}).items():
            for field in ("short_name", "long_name", "label"):
                val = entry.get(field, "")
                if val and (val != val.strip() or any(ch in val for ch in ("\u2013", "\u2014"))):
                    if any(k in entry["full_path"].upper() for k in ("GOES", "METEOSAT", "HIMAWARI", "GMS", "MTSAT", "FENGYUN", "FY-", "INSAT", "KALPANA", "COMS", "KOMPSAT", "ELEKTRO", "GOMS", "ABI", "AHI", "AMI", "SEVIRI", "MVIRI", "VISSR", "VIRR", "AGRI", "GIIRS", "FCI", "IRS", "GLM", "MTG", "GEOXO", "MSU-GS", "NOAA", "EUMETSAT", "JMA", "ISRO", "KMA", "CMA", "ROSHYDROMET", "GEO")):
                        defects.append({
                            "scheme": scheme,
                            "uuid": uid,
                            "field": field,
                            "value": repr(val),
                            "full_path": entry["full_path"],
                        })

    def has_match(scheme: str, pattern: str) -> list[tuple[str, str]]:
        rx = re.compile(pattern, re.I)
        out = []
        for uid, entry in schemes.get(scheme, {}).items():
            if rx.search(entry["short_name"]) or rx.search(entry["label"]) or rx.search(entry["full_path"]):
                out.append((uid, entry["full_path"]))
        return out

    check_items = {
        "platforms": [
            r"\bGOES-16\b", r"\bGOES-17\b", r"\bGOES-18\b", r"\bGOES-19\b", r"\bGOES-1[0-5]\b",
            r"\bGeoXO\b", r"\bMTG-I1\b", r"\bMTG-I2\b", r"\bMTG-S1\b", r"\bMeteosat-1[0-3]\b",
            r"\bMeteosat-8\b", r"\bMeteosat-9\b", r"\bMeteosat-7\b",
            r"\bMTSAT-1R?\b", r"\bMTSAT-2\b", r"\bHimawari-8\b", r"\bHimawari-9\b", r"\bHimawari-10\b",
            r"\bFY-2A\b", r"\bFY-2B\b", r"\bFY-2C\b", r"\bFY-2D\b", r"\bFY-2E\b", r"\bFY-2F\b", r"\bFY-2G\b", r"\bFY-2H\b",
            r"\bFY-4A\b", r"\bFY-4B\b", r"\bFY-4C\b",
            r"\bINSAT-3D\b", r"\bINSAT-3DR\b", r"\bINSAT-3DS\b",
            r"\bGK-?2A\b", r"\bGK-?2B\b", r"\bGK-?5\b", r"\bCheollian", r"\bGEO-KOMPSAT",
            r"\bElektro-L N1\b", r"\bElektro-L N2\b", r"\bElektro-L N3\b", r"\bElektro-L N4\b", r"\bElektro-L N5\b",
            r"\bGOMS-1\b", r"\bArktika-M\b", r"\bDSCOVR\b", r"\bSWFO-L1\b", r"\bSOLAR-1\b", r"\bTEMPO\b",
        ],
        "instruments": [
            r"\bABI\b", r"\bAHI\b", r"\bAMI\b", r"\bFCI\b", r"\bAGRI\b", r"\bGHI\b",
            r"\bGIIRS\b", r"\bIRS\b", r"\bGHMI\b", r"\bGHMS\b", r"\bGXS\b", r"\bGXI\b", r"\bGKMI\b",
            r"\bGLM\b", r"\bLMI\b", r"\bSEVIRI\b", r"\bMVIRI\b", r"\bMSU-GS\b",
            r"\bVISSR\b", r"\bS-VISSR\b", r"\bVAS\b", r"\bJAMI\b", r"\bGOCI-II\b",
            r"\bGEMS\b", r"\bSUVI\b", r"\bEXIS\b", r"\bSEISS\b", r"\bCCOR-1\b", r"\bKSEM\b", r"\bGGAK",
            r"\bSentinel-4\b",
        ],
        "ProjectionName": [r"geostationary", r"geos", r"cgms", r"normalized geostationary"],
        "DataFormat": [r"\bHRIT\b", r"\bLRIT\b", r"\bGRB\b", r"\bGVAR\b", r"\bBUFR\b", r"\bGRIB", r"\bZarr\b", r"\bCOG\b", r"Cloud Optimized", r"\bHSD\b", r"\bNetCDF\b", r"\bHDF5\b"],
        "providers": [r"\bKASA\b", r"\bNSMC\b", r"\bMOSDAC\b", r"\bNMSC\b", r"\bROSHYDROMET\b", r"\bPLANETA\b", r"\bKMA\b", r"\bEUMETSAT\b", r"\bJMA\b", r"\bIMD\b", r"\bCMA\b"],
    }

    coverage: dict[str, dict[str, list[str]]] = {}
    for scheme, patterns in check_items.items():
        found_list = []
        missing_list = []
        for pat in patterns:
            matches = has_match(scheme, pat)
            if matches:
                found_list.append(f"{pat} -> {len(matches)} match(es): {matches[0][1][:80]}")
            else:
                missing_list.append(pat)
        coverage[scheme] = {"found": found_list, "missing": missing_list}

    return {"formatting_defects": defects, "coverage": coverage}


def main() -> int:
    out_dir = Path("data/gcmd")
    payload = build_index(out_dir)
    report = audit_geo_coverage(payload)
    audit_path = out_dir / "audit_report.json"
    audit_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nAudit report written to {audit_path}")
    print(f"Formatting defects found: {len(report['formatting_defects'])}")
    for scheme, cov in report["coverage"].items():
        print(f"  [{scheme}] found={len(cov['found'])}, missing={len(cov['missing'])}")
        if cov["missing"]:
            print(f"    missing: {', '.join(cov['missing'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
