#!/usr/bin/env python3
"""Validate LEDGER.md, bibliography sync, citations, GCMD KMS links, BUGS.md, secrets, media, and URLs."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import re
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from append_ledger import load_ledger  # noqa: E402
from merge_bib import merge_bib, parse_bib_entries  # noqa: E402

STAGE_DOC_MAP: dict[str, list[str]] = {
    "0": [
        "index.qmd",
        "chapters/00-introduction-geo-constellation-in-action.qmd",
    ],
    "1": [
        "chapters/01-foundations-geo-orbits-radiative-transfer.qmd",
        "chapters/02-origins-politics-funding-global-governance.qmd",
    ],
    "2": [
        "chapters/03-spacecraft-bus-primer-and-goes-hardware.qmd",
        "chapters/04-meteosat-and-himawari-spacecraft.qmd",
        "chapters/05-fengyun-insat-cheollian-elektro-spacecraft.qmd",
    ],
    "3": [
        "chapters/06-optical-imagers-mechanics-optics-detectors.qmd",
        "chapters/07-hyperspectral-sounders-lightning-space-weather-air-quality.qmd",
    ],
    "4": [
        "chapters/08-communications-protocols-and-ground-stations.qmd",
        "chapters/09-operations-planning-ground-processing-software.qmd",
        "chapters/10-geolocation-inr-and-map-projections.qmd",
    ],
    "5": [
        "chapters/11-cloud-platforms-and-public-data-programs.qmd",
        "chapters/12-user-software-ecosystems-geo-and-landsat-heritage.qmd",
        "chapters/13-algorithms-and-scientific-community-research.qmd",
    ],
    "6": [
        "chapters/14-comparisons-geo-fleet-remote-sensing-and-geo-spacecraft.qmd",
        "chapters/15-cross-program-influence-geo-weather-and-landsat.qmd",
        "chapters/16-wmo-global-coordination-and-next-generation-upgrades.qmd",
        "chapters/17-key-people-companies-organizations-chronology.qmd",
    ],
    "7": [
        "appendices/A-diy-ground-station.qmd",
        "appendices/B-orbital-catalog.qmd",
        "appendices/C-spectral-sensor-master-tables.qmd",
        "appendices/D-code-reproducibility-and-gcmd-index.qmd",
        "appendices/E-glossary-acronyms.qmd",
    ],
    "8": [],
}

FORBIDDEN_URL_RE = re.compile(r"vertexaisearch\.cloud\.google\.com/grounding-api-redirect", re.I)
SECRET_PATTERNS = [
    re.compile(r"(A3T[A-Z0-9]|AKIA|AGPA|AIDA|AROA|AIPA|ANPA|ANVA|ASIA)[A-Z0-9]{16}"),
    re.compile(r"AIza[0-9A-Za-z_-]{35}"),
    re.compile(r"ya29\.[0-9A-Za-z_-]+"),
]
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}")
URL_RE = re.compile(r"https?://[^\s<>\"'`{}]+")
CITE_TOKEN_RE = re.compile(r"(?<![A-Za-z0-9_])@([A-Za-z0-9_:\-]+)")
MD_LINK_URL_RE = re.compile(r"\]\((https?://[^()\s]+(?:\([^()\s]*\)[^()\s]*)*)\)")
DOI_FIELD_RE = re.compile(r"doi\s*=\s*\{([^}]+)\}", re.I)
YT_RE = re.compile(r"https://(?:www\.)?youtube\.com/watch\?v=[A-Za-z0-9_\-]+")
GKV_LINK_RE = re.compile(
    r"https://gkv-keyword\.earthdatacloud\.nasa\.gov/scheme/([A-Za-z0-9_\-]+)/([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12})"
)
GKV_ANY_RE = re.compile(r"https://gkv-keyword\.earthdatacloud\.nasa\.gov/[^\s)\]]*")
PLACEHOLDER_RE = re.compile(r"\b(?:TBD|TODO|FIXME)\b|<!--\s*STUB:")
REQUIRED_BUGS_SECTIONS = [
    "## 1. NASA GCMD Keyword & Infrastructure Defects",
    "## 2. Proposed New Keywords to Add to NASA GCMD",
    "## 3. Wikipedia Entry Issues",
    "## 4. Primary & Agency Source Material Issues",
    "## 5. Software, Cloud Catalog & Dataset Issues",
]


def normalize_stage(raw_stage: str) -> str:
    s = raw_stage.strip().lower()
    if s == "all":
        return "all"
    if s.startswith("stage-"):
        s = s[len("stage-"):]
    if s in {"0a", "0b"}:
        return "0"
    if s in STAGE_DOC_MAP:
        return s
    raise ValueError(f"Unsupported stage {raw_stage!r}")


def docs_for_stage(stage: str) -> list[Path]:
    norm = normalize_stage(stage)
    max_s = 8 if norm == "all" else int(norm)
    seen: list[str] = []
    for s in range(0, max_s + 1):
        for p in STAGE_DOC_MAP.get(str(s), []):
            if p not in seen:
                seen.append(p)
    return [Path(p) for p in seen]


def strip_trailing_punct(url: str) -> str:
    url = url.rstrip(".,;:}")
    while url.endswith(")") and url.count(")") > url.count("("):
        url = url[:-1]
    return url


def extract_urls(text: str) -> list[str]:
    found: set[str] = set()
    spans: list[tuple[int, int]] = []
    for m in MD_LINK_URL_RE.finditer(text):
        found.add(strip_trailing_punct(m.group(1)))
        spans.append(m.span(1))
    for m in URL_RE.finditer(text):
        s, e = m.span(0)
        if any(a <= s < b for a, b in spans):
            continue
        found.add(strip_trailing_punct(m.group(0)))
    return sorted(found)


def check_leaf_subsection_gcmd(doc: Path, txt: str, gcmd_schemes: dict[str, dict]) -> tuple[int, list[str]]:
    """Verify every leaf content section/subsection (## or ###) ends with >=2 valid GCMD links."""
    errors: list[str] = []
    gcmd_count = 0

    # Strip fenced code blocks and backticked template URLs before checking GKV links
    txt_clean = re.sub(r"```.*?```", "", txt, flags=re.S)
    txt_clean = re.sub(r"`[^`\n]*<scheme>[^`\n]*`", "", txt_clean)
    for m in GKV_ANY_RE.finditer(txt_clean):
        raw_url = strip_trailing_punct(m.group(0))
        if raw_url.rstrip("/") == "https://gkv-keyword.earthdatacloud.nasa.gov":
            continue
        parsed = GKV_LINK_RE.fullmatch(raw_url)
        if not parsed:
            errors.append(f"{doc}: malformed GKV link (expected /scheme/<scheme>/<uuid>): {raw_url}")
            continue
        scheme, uid = parsed.group(1), parsed.group(2)
        if scheme not in gcmd_schemes:
            errors.append(f"{doc}: unknown GCMD scheme {scheme!r} in {raw_url}")
        elif uid not in gcmd_schemes[scheme]:
            errors.append(f"{doc}: invalid/missing GCMD UUID {uid} in scheme {scheme!r}")
        else:
            gcmd_count += 1

    # Skip leaf-section presence check on preface & Glossary (Appendix E)
    requires_subsection_gcmd = (
        doc.parent.name == "chapters"
        or doc.name in {
            "A-diy-ground-station.qmd",
            "B-orbital-catalog.qmd",
            "C-spectral-sensor-master-tables.qmd",
            "D-code-reproducibility-and-gcmd-index.qmd",
        }
    )
    if not requires_subsection_gcmd:
        return gcmd_count, errors

    # Strip fenced code blocks (preserving newlines? no, strip cleanly so # comments don't act as headings)
    lines = txt.splitlines()
    headings: list[tuple[int, int, str]] = []  # (line_idx, level, title)
    in_code = False
    in_yaml = False
    for idx, line in enumerate(lines):
        if idx == 0 and line.strip() == "---":
            in_yaml = True
            continue
        if in_yaml:
            if line.strip() == "---":
                in_yaml = False
            continue
        if line.strip().startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        hm = re.match(r"^(#{2,3})\s+(.*)$", line)
        if hm:
            headings.append((idx, len(hm.group(1)), hm.group(2).strip()))

    # Identify leaf sections: level 3 headings, or level 2 headings NOT immediately followed by a level 3 heading before the next level 2 heading
    for i, (line_idx, level, title) in enumerate(headings):
        if title.startswith("Further Reading, Wikipedia, and Video Resources"):
            continue
        next_line_idx = headings[i + 1][0] if i + 1 < len(headings) else len(lines)
        if level == 2:
            # Is there any level 3 heading before the next level 2 heading?
            has_child = False
            for j in range(i + 1, len(headings)):
                if headings[j][1] == 2:
                    break
                if headings[j][1] == 3:
                    has_child = True
                    break
            if has_child:
                continue
        section_body = "\n".join(lines[line_idx + 1 : next_line_idx])
        kw_lines = [ln.strip() for ln in section_body.splitlines() if ln.strip().startswith("**NASA GCMD Keywords:**")]
        if not kw_lines:
            errors.append(f"{doc}: leaf section {title!r} missing '**NASA GCMD Keywords:**' block")
            continue
        gkv_matches = GKV_LINK_RE.findall(kw_lines[-1])
        if len(gkv_matches) < 2:
            errors.append(
                f"{doc}: leaf section {title!r} requires >= 2 verified GCMD links on '**NASA GCMD Keywords:**' line, found {len(gkv_matches)}"
            )

    return gcmd_count, errors


_HOST_LOCKS: dict[str, threading.Lock] = {}
_HOST_LOCKS_GUARD = threading.Lock()
_HOST_LAST_CALL: dict[str, float] = {}


def _pace_host(url: str) -> None:
    host = urllib.parse.urlparse(url).netloc.lower()
    if any(d in host for d in ("noaa.gov", "nasa.gov", "usgs.gov", "eumetsat.int")):
        min_gap = 0.3
    else:
        return
    with _HOST_LOCKS_GUARD:
        lock = _HOST_LOCKS.setdefault(host, threading.Lock())
    with lock:
        now = time.monotonic()
        last = _HOST_LAST_CALL.get(host, 0.0)
        wait = min_gap - (now - last)
        if wait > 0:
            time.sleep(wait)
        _HOST_LAST_CALL[host] = time.monotonic()


def _load_url_cache(cache_path: Path, ttl_seconds: int = 86400) -> dict[str, dict]:
    if not cache_path.exists():
        return {}
    try:
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
        if not isinstance(raw, dict):
            return {}
        now = time.time()
        return {
            u: meta
            for u, meta in raw.items()
            if isinstance(meta, dict) and (now - float(meta.get("ts", 0))) < ttl_seconds
        }
    except Exception:  # noqa: BLE001
        return {}


def check_single_url(url: str) -> tuple[str, str, str]:
    clean_url = strip_trailing_punct(url)
    headers = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36"}
    if "youtube.com/watch" in clean_url or "youtu.be/" in clean_url:
        oembed = (
            "https://www.youtube.com/oembed?url="
            + urllib.parse.quote(clean_url, safe="")
            + "&format=json"
        )
        req = urllib.request.Request(oembed, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=12) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                ok = resp.status == 200 and "title" in data
                return clean_url, ("OK" if ok else "FAIL"), f"oEmbed ({data.get('title', '')[:45]})"
        except Exception as exc:  # noqa: BLE001
            return clean_url, "FAIL", f"YouTube oEmbed failed: {exc}"

    use_get = False
    code_str = ""
    proc_returncode = 1
    proc_stderr = ""
    for attempt in range(4):
        _pace_host(clean_url)
        cmd = [
            "curl", "-sSL", "--max-time", "20",
            "-A", headers["User-Agent"],
            "-o", "/dev/null", "-w", "%{http_code}",
        ]
        if use_get:
            cmd.extend(["-r", "0-0"])
        else:
            cmd.append("-I")
        cmd.append(clean_url)
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        proc_returncode = proc.returncode
        proc_stderr = proc.stderr
        code_str = proc.stdout.strip()
        if proc_returncode == 0 and code_str.isdigit():
            code = int(code_str)
            if 200 <= code < 400:
                return clean_url, "OK", f"HTTP {code}"
            if code in {403, 404, 405, 501} and not use_get:
                use_get = True
                continue
            if code in {429, 502, 503, 504} and attempt < 3:
                time.sleep(1.5 * (attempt + 1))
                continue
            if code in {403, 405, 418, 429} and any(
                d in clean_url for d in ("doi.org", "sciencedirect", "wiley", "tandfonline", "ametsoc.org", "springer", "agu.onlinelibrary", "ieee", "mdpi.com")
            ):
                return clean_url, "WARN", f"HTTP {code} (publisher bot-protection)"
            return clean_url, "FAIL", f"HTTP {code}"
        if attempt < 3:
            time.sleep(1.5 * (attempt + 1))
    return clean_url, "FAIL", f"curl exit {proc_returncode}: {proc_stderr.strip()[:80]}"


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate geosync-weather-sats reference book")
    parser.add_argument("--stage", default="0b", help="Stage (0..8, stage-0b..stage-8, or 'all')")
    parser.add_argument("--check-urls", action="store_true", help="Verify Wikipedia, YouTube, and primary URLs")
    parser.add_argument("--refresh-urls", action="store_true", help="Ignore 24h .url_cache.json")
    parser.add_argument("--min-words", type=int, default=1800, help="Min words for completed chapters")
    args = parser.parse_args()

    errors: list[str] = []
    warnings: list[str] = []

    # 1. Validate LEDGER.md
    try:
        ledger_entries = load_ledger(Path("LEDGER.md"))
        print(f"[PASS] LEDGER.md: {len(ledger_entries)} valid JSONL records")
    except Exception as exc:  # noqa: BLE001
        errors.append(f"LEDGER.md validation failed: {exc}")

    # 2. Validate BUGS.md
    bugs_path = Path("BUGS.md")
    if not bugs_path.exists():
        errors.append("BUGS.md missing")
    else:
        bugs_txt = bugs_path.read_text(encoding="utf-8")
        for sec in REQUIRED_BUGS_SECTIONS:
            if sec not in bugs_txt:
                errors.append(f"BUGS.md missing required section: {sec}")
        print("[PASS] BUGS.md: required sections present")

    # 3. Load GCMD KMS snapshot
    gcmd_index_path = Path("data/gcmd/index.json")
    gcmd_schemes: dict[str, dict] = {}
    if not gcmd_index_path.exists():
        errors.append("data/gcmd/index.json missing; run python3 scripts/fetch_gcmd_kms.py")
    else:
        gcmd_data = json.loads(gcmd_index_path.read_text(encoding="utf-8"))
        gcmd_schemes = gcmd_data.get("schemes", {})
        print(
            f"[PASS] GCMD KMS snapshot v{gcmd_data.get('keyword_version', '?')}: "
            f"{sum(len(v) for v in gcmd_schemes.values())} concepts across {len(gcmd_schemes)} schemes"
        )

    # 4. Check references.bib sync
    if merge_bib(Path("bib"), Path("references.bib"), check_only=True) != 0:
        errors.append("references.bib is out of sync with bib/*.bib")

    bib_path = Path("references.bib")
    bib_keys: set[str] = set()
    bib_urls: list[str] = []
    bib_dois: list[str] = []
    if bib_path.exists():
        bib_text = bib_path.read_text(encoding="utf-8")
        for k, raw in parse_bib_entries(bib_text, bib_path):
            bib_keys.add(k)
            dm = DOI_FIELD_RE.search(raw)
            if dm:
                bib_dois.append(dm.group(1).strip())
        bib_urls = extract_urls(bib_text)
        print(f"[PASS] references.bib: {len(bib_keys)} citation keys loaded ({len(bib_dois)} DOIs)")
    else:
        errors.append("references.bib missing")

    # 4b. Check _quarto.yml chapter/appendix consistency (AGENTS.md 6.3)
    quarto_yml = Path("_quarto.yml")
    if quarto_yml.exists():
        qtxt = quarto_yml.read_text(encoding="utf-8")
        listed_qmds = re.findall(r"-\s+((?:index|chapters/[^\s]+|appendices/[^\s]+)\.qmd)\b", qtxt)
        for qpath in listed_qmds:
            if not Path(qpath).exists():
                errors.append(f"_quarto.yml references missing file: {qpath}")
        print(f"[PASS] _quarto.yml: {len(listed_qmds)} document path(s) verified on disk")

    # 5. Scan repo files for forbidden URLs & secret patterns
    scan_dirs = [Path("chapters"), Path("appendices"), Path("code"), Path("scripts"), Path("tests"), Path("reviews"), Path("data"), Path("bib")]
    text_files = [Path("index.qmd"), Path("README.md"), Path("BUGS.md")]
    for d in scan_dirs:
        if d.exists():
            text_files.extend(
                p for p in d.rglob("*")
                if p.is_file() and p.suffix in {".qmd", ".md", ".py", ".js", ".bib", ".json", ".txt"} and d.name != "gcmd"
            )
    for tf in text_files:
        if not tf.exists():
            continue
        content = tf.read_text(encoding="utf-8", errors="ignore")
        if tf.name != "validate_book.py" and FORBIDDEN_URL_RE.search(content):
            errors.append(f"{tf}: contains forbidden grounding-api-redirect URL")
        for pat in SECRET_PATTERNS:
            if pat.search(content):
                errors.append(f"{tf}: matches git-secrets pattern {pat.pattern}")

    # 6. Validate active stage documents
    target_docs = docs_for_stage(args.stage)
    urls_to_check: set[str] = set(bib_urls)
    non_bib_prefixes = ("tbl-", "fig-", "sec-", "eq-", "lst-", "app-", "wrn-", "nte-", "tip-", "imp-", "cau-")
    total_gcmd_links = 0

    for doc in target_docs:
        if not doc.exists():
            errors.append(f"Missing expected document: {doc}")
            continue
        txt = doc.read_text(encoding="utf-8")
        if PLACEHOLDER_RE.search(txt):
            errors.append(f"{doc}: contains TBD/TODO/FIXME/STUB marker")

        body_no_yaml = txt.split("---", 2)[2] if txt.startswith("---") and len(txt.split("---", 2)) == 3 else txt
        body_no_urls = URL_RE.sub("", body_no_yaml)
        words = len(re.findall(r"\b[A-Za-z][A-Za-z0-9'\-]*\b", body_no_urls))
        if doc.parent.name == "chapters" and words < args.min_words:
            errors.append(f"{doc}: prose word count {words} < minimum {args.min_words}")

        # GCMD validation
        if gcmd_schemes:
            cnt, gerrs = check_leaf_subsection_gcmd(doc, txt, gcmd_schemes)
            total_gcmd_links += cnt
            errors.extend(gerrs)

        # Strip fenced code, inline code, URLs, emails, YAML before citation check
        stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
        stripped = re.sub(r"`[^`\n]+`", "", stripped)
        stripped = URL_RE.sub("", stripped)
        stripped = EMAIL_RE.sub("", stripped)
        if stripped.startswith("---"):
            parts = stripped.split("---", 2)
            if len(parts) == 3:
                stripped = parts[2]

        found_cites: list[str] = []
        for m in CITE_TOKEN_RE.finditer(stripped):
            key = m.group(1)
            if key.startswith(non_bib_prefixes):
                continue
            found_cites.append(key)
            if key not in bib_keys:
                errors.append(f"{doc}: undefined BibTeX citation @{key}")

        if (doc.parent.name == "chapters" or doc.name in {"A-diy-ground-station.qmd", "B-orbital-catalog.qmd", "C-spectral-sensor-master-tables.qmd", "D-code-reproducibility-and-gcmd-index.qmd"}) and len(found_cites) < 3:
            errors.append(f"{doc}: only {len(found_cites)} primary citations (require >= 3)")

        # Media & Further Reading checks
        doc_urls = extract_urls(txt)
        wiki_links = [u for u in doc_urls if u.startswith("https://en.wikipedia.org/wiki/")]
        yt_links = [u for u in doc_urls if YT_RE.match(u)]
        requires_media = (
            doc.name == "index.qmd"
            or doc.parent.name == "chapters"
            or doc.name in {
                "A-diy-ground-station.qmd",
                "B-orbital-catalog.qmd",
                "C-spectral-sensor-master-tables.qmd",
                "D-code-reproducibility-and-gcmd-index.qmd",
            }
        )
        if requires_media:
            min_wiki = 3 if (doc.parent.name == "chapters" and not doc.name.startswith("00-")) else 2
            if len(wiki_links) < min_wiki:
                errors.append(f"{doc}: requires >= {min_wiki} Wikipedia links, found {len(wiki_links)}")
            if len(yt_links) < 1:
                errors.append(f"{doc}: requires >= 1 YouTube link, found {len(yt_links)}")
            if "## Further Reading, Wikipedia, and Video Resources" not in txt:
                errors.append(f"{doc}: missing '## Further Reading, Wikipedia, and Video Resources' section")
            else:
                fr_section = txt.split("## Further Reading, Wikipedia, and Video Resources", 1)[1]
                fr_clean = re.sub(r"`[^`\n]+`", "", EMAIL_RE.sub("", URL_RE.sub("", fr_section)))
                fr_cites = CITE_TOKEN_RE.findall(fr_clean)
                fr_bib_cites = [c for c in fr_cites if not c.startswith(non_bib_prefixes)]
                if len(fr_bib_cites) < 2:
                    errors.append(f"{doc}: Further Reading section requires >= 2 scholarly citations, found {len(fr_bib_cites)}")

        for u in doc_urls:
            # Skip gkv SPA links from HTTP checking (validated strictly against KMS snapshot above)
            if "gkv-keyword.earthdatacloud.nasa.gov" in u:
                continue
            urls_to_check.add(u)

    if gcmd_schemes:
        print(f"[PASS] GCMD link check: {total_gcmd_links} verified KMS deep links across {len(target_docs)} doc(s)")

    if args.check_urls and bib_dois:
        doi_cache_path = Path(".url_cache.json")
        doi_cache = {} if args.refresh_urls else _load_url_cache(doi_cache_path)
        updated_doi = False
        for doi in sorted(set(bib_dois)):
            ck = f"doi:{doi}"
            if ck in doi_cache:
                print(f"  [DOI OK] {doi} -> cached")
                continue
            api_url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
            ok_doi = False
            last_exc: Exception | None = None
            for attempt in range(4):
                time.sleep(0.15 * (attempt + 1))
                req = urllib.request.Request(api_url, headers={"User-Agent": "geosync-weather-sats/1.0 (mailto:schwehr@example.org)"})
                try:
                    with urllib.request.urlopen(req, timeout=15) as resp:
                        if resp.status == 200:
                            print(f"  [DOI OK] {doi} -> Crossref HTTP 200")
                            doi_cache[ck] = {"ts": time.time(), "msg": "Crossref 200"}
                            updated_doi = True
                            ok_doi = True
                            break
                except urllib.error.HTTPError as exc:
                    last_exc = exc
                    if exc.code in {429, 502, 503, 504} and attempt < 3:
                        time.sleep(1.5 * (attempt + 1))
                        continue
                    break
                except Exception as exc:  # noqa: BLE001
                    last_exc = exc
                    if attempt < 3:
                        time.sleep(1.0 * (attempt + 1))
                        continue
                    break
            if not ok_doi:
                errors.append(f"Broken DOI {doi}: Crossref check failed ({last_exc})")
        if updated_doi:
            doi_cache_path.write_text(json.dumps(doi_cache, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    if args.check_urls and urls_to_check:
        cache_path = Path(".url_cache.json")
        cache = {} if args.refresh_urls else _load_url_cache(cache_path)
        sorted_urls = sorted({strip_trailing_punct(u) for u in urls_to_check if "gkv-keyword.earthdatacloud.nasa.gov" not in u})
        cached_urls = [u for u in sorted_urls if u in cache]
        uncached_urls = [u for u in sorted_urls if u not in cache]
        print(f"Checking {len(sorted_urls)} URLs ({len(cached_urls)} cached OK within 24h, {len(uncached_urls)} live)...")
        for url in cached_urls:
            print(f"  [URL OK] {url} -> cached ({cache[url].get('msg', 'OK')})")
        if uncached_urls:
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                results = list(pool.map(check_single_url, uncached_urls))
            updated = False
            for url, level, msg in results:
                if level == "OK":
                    print(f"  [URL OK] {url} -> {msg}")
                    cache[url] = {"ts": time.time(), "msg": msg}
                    updated = True
                elif level == "WARN":
                    warnings.append(f"URL WARN {url}: {msg}")
                else:
                    errors.append(f"Broken URL {url}: {msg}")
            if updated:
                cache_path.write_text(json.dumps(cache, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    for w in warnings:
        print(f"[WARN] {w}")
    if errors:
        for e in errors:
            print(f"[FAIL] {e}", file=sys.stderr)
        return 1

    print(f"[PASS] Validation succeeded for stage={args.stage} ({len(target_docs)} documents)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
