#!/usr/bin/env python3
"""Search the local NASA GCMD KMS snapshot (data/gcmd/index.json) and print verified GKV links."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

INDEX_PATH = Path("data/gcmd/index.json")


def main() -> int:
    parser = argparse.ArgumentParser(description="Lookup verified NASA GCMD KMS concepts")
    parser.add_argument("query", help="Case-insensitive regex query")
    parser.add_argument(
        "--scheme",
        default="all",
        help="KMS scheme shortName (e.g., sciencekeywords, platforms, instruments, providers) or 'all'",
    )
    parser.add_argument("--limit", type=int, default=20, help="Max results to display")
    parser.add_argument("--markdown", action="store_true", help="Emit bare Markdown links only")
    args = parser.parse_args()

    if not INDEX_PATH.exists():
        print(f"ERROR: {INDEX_PATH} not found; run python3 scripts/fetch_gcmd_kms.py", file=sys.stderr)
        return 1

    data = json.loads(INDEX_PATH.read_text(encoding="utf-8"))
    viewer_base = data["viewer_base"]
    schemes = data["schemes"]
    if args.scheme != "all":
        if args.scheme not in schemes:
            print(f"ERROR: unknown scheme {args.scheme!r}; choices: {sorted(schemes)}", file=sys.stderr)
            return 1
        target_schemes = [args.scheme]
    else:
        target_schemes = list(schemes.keys())

    rx = re.compile(args.query, re.I)
    hits: list[tuple[int, str, str, dict]] = []
    for scheme in target_schemes:
        for uid, entry in schemes[scheme].items():
            text = f"{entry['label']} | {entry['short_name']} | {entry['long_name']} | {entry['full_path']}"
            if rx.search(text):
                # Prefer exact label matches, then leaf/shorter paths
                score = 0 if rx.fullmatch(entry["label"]) else (1 if rx.search(entry["label"]) else 2)
                hits.append((score, scheme, uid, entry))

    hits.sort(key=lambda t: (t[0], len(t[3]["full_path"]), t[1], t[3]["label"]))
    for _, scheme, uid, entry in hits[: args.limit]:
        url = f"{viewer_base}/{scheme}/{uid}"
        label = entry["label"]
        if args.markdown:
            print(f"[{label}]({url})")
        else:
            print(f"[{scheme}] [{label}]({url})  ::  {entry['full_path']}")
    if not args.markdown:
        print(f"\nShowing {min(len(hits), args.limit)} of {len(hits)} match(es) (KMS v{data['keyword_version']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
