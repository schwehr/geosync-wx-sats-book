# AGENTS.md — Operational Governance for *Geosynchronous Weather Satellites*

This repository contains the academic reference book ***Geosynchronous Weather Satellites: Politics, Engineering, Data Systems, and Global Earth Observation***, covering GOES, Meteosat, Himawari, Fengyun, INSAT-3D (and INSAT/Kalpana), Cheollian (COMS/GEO-KOMPSAT), and Elektro-L (GOMS/Elektro-L), together with reproducible Python/GEE code, NASA GCMD KMS v25.5 verification snapshots, CelesTrak orbital catalogs, `BUGS.md`, and multi-model adversarial review logs.

Every AI agent and contributor operating in this repository **MUST** obey the following rules.

---

## 1. Mandatory `LEDGER.md` JSONL Protocol

`LEDGER.md` is an append-only **JSON Lines (`.jsonl`)** audit log recording every prompt, deep topic analysis, architectural decision, subagent prompt, primary-source research verification, draft, adversarial review, remediation, verification, and git commit.

### Format Rules
1. **Strict JSONL only**: Every non-empty line in `LEDGER.md` MUST be a single valid JSON object on one line. Do **not** add Markdown headings, prose, or code fences (` ``` `) to `LEDGER.md`.
2. **Required schema** for every entry:
   ```json
   {"seq":1,"timestamp":"2026-12-30T15:46:00Z","stage":"stage-0a","type":"user_prompt","actor":"user","model":"human","summary":"...","details":{}}
   ```
   - `seq` (int): Strictly contiguous `1, 2, 3, ...`.
   - `timestamp` (str): ISO-8601 UTC timestamp (`YYYY-MM-DDTHH:MM:SSZ`).
   - `stage` (str): Construction stage (`stage-0a`, `stage-0b`, `stage-1`, ..., `stage-8`).
   - `type` (str): One of `user_prompt`, `decision`, `topic_analysis`, `subagent_prompt`, `research`, `draft`, `adversarial_review`, `remediation`, `verification`, `commit`.
   - `actor` (str): `user`, `coordinator`, or the subagent role name.
   - `model` (str): Exact model identifier used (e.g., `human`, `Gemini 4 Neon (High)`, `Gemini 4 Hydrogen (High)`, `Gemini Helium (High)`). Never log generic placeholders like `"agent"` or `"coordinator"` for `draft`, `adversarial_review`, or `remediation` entries.
   - `summary` (str): Concise one-line description.
   - `details` (object): Structured metadata (files touched, findings count, verification metrics, commit message).
3. **Single-writer rule**: Parallel subagents MUST NOT edit `LEDGER.md`, `BUGS.md`, `references.bib`, or `_quarto.yml` directly. Only the coordinator appends to `LEDGER.md` via:
   ```bash
   python3 scripts/append_ledger.py --stage <stage> --type <type> --actor <actor> --model <model> --summary "<summary>" --details '<json>'
   ```
4. **Validation**: Before every commit, validate `LEDGER.md` with:
   ```bash
   jq -e . LEDGER.md > /dev/null && python3 scripts/append_ledger.py --validate-only
   ```

---

## 2. Multi-Model Adversarial Review Requirement

1. **No self-review**: No stage may be reviewed solely by the model that drafted it.
2. **At least two distinct LLM models per stage**: Every stage (`stage-0b` through `stage-8`) must undergo parallel, **read-only** adversarial review by at least two subagents running on **different** LLM models from the author:
   - **Authoring model**: `Gemini 4 Neon (High)`
   - **Reviewer A (Technical, Physics, Hardware, Geolocation, Code, Citations & GCMD KMS Adversary)**: `Gemini 4 Hydrogen (High)` (READ-ONLY)
   - **Reviewer B (Pedagogy, Completeness, Academic Style, Media & `BUGS.md` Adversary)**: `Gemini Helium (High)` (READ-ONLY)
3. **Review artifacts**: Consolidated findings and dispositions are written by the coordinator to `reviews/stage-<N>-adversarial-review.md` and logged in `LEDGER.md`.
4. **Blocking severity rule**: All **P0** (critical factual/math/build/broken-link/invalid-GCMD-UUID errors) and **P1** (major omissions, unexplained jargon, missing subsection GCMD keywords, or structural inconsistencies) findings MUST be remediated and re-verified before committing the stage.

---

## 3. NASA GCMD Keywords Per Subsection (KMS v25.5 Verified)

1. The NASA GCMD Keyword Viewer at `https://gkv-keyword.earthdatacloud.nasa.gov/` is a React SPA whose valid deep-link pattern is:
   `https://gkv-keyword.earthdatacloud.nasa.gov/scheme/<scheme>/<uuid>`
   Because the SPA returns HTTP 200 for *every* path, HTTP 200 alone does not prove validity.
2. All GCMD `(scheme, uuid)` pairs MUST be queried from the live KMS v25.5 snapshot in `data/gcmd/index.json` using:
   ```bash
   python3 scripts/gcmd_lookup.py --scheme <scheme> "<regex>"
   ```
   Never invent, guess, or recall GCMD UUIDs from memory.
3. Every leaf content section/subsection (every `###` subsection, and every `##` section without `###` children, excluding `## Further Reading, Wikipedia, and Video Resources`) in every chapter and Appendices A–D MUST end with:
   ```markdown
   **NASA GCMD Keywords:** [LABEL 1](https://gkv-keyword.earthdatacloud.nasa.gov/scheme/<scheme>/<uuid>) · [LABEL 2](https://gkv-keyword.earthdatacloud.nasa.gov/scheme/<scheme>/<uuid>) · [LABEL 3](https://gkv-keyword.earthdatacloud.nasa.gov/scheme/<scheme>/<uuid>)
   ```
   Include at least **2** (typically 3–6) verified GKV links per leaf section/subsection.
4. `scripts/validate_book.py` enforces both presence and exact `(scheme, uuid)` membership in `data/gcmd/index.json`.

---

## 4. Mandatory `BUGS.md` Logging

Whenever research, authoring, code testing, or adversarial review uncovers a verified defect, discrepancy, deprecation, or gap in:
1. **NASA GCMD Keywords & Infrastructure** (misclassifications, Unicode typos, stale viewer URLs, missing entries),
2. **Proposed New Keywords to Add to NASA GCMD** (verified absent from `data/gcmd/index.json`),
3. **Wikipedia Entries** (factual errors, outdated operational statuses, broken technical claims vs. primary sources),
4. **Primary & Agency Source Material** (errata, dead/moved URLs, conflicting specs across agencies/OSCAR/eoPortal), or
5. **Software, Cloud Catalogs & Datasets** (bugs, projection quirks such as `sweep='x'` vs `sweep='y'`, metadata discrepancies, deprecated buckets/APIs),

subagents report them with exact URLs/UUIDs/evidence to the coordinator, who records them in the corresponding section of `BUGS.md`.

---

## 5. Primary References, Pedagogy, Epistemic Standards, and Media Hygiene

1. **Authoritative primary sources**: Cite peer-reviewed papers, WMO/CGMS/GSICS reports, NOAA/NASA/NESDIS/EUMETSAT/ESA/JMA/JAXA/CMA/NSMC/ISRO/IMD/KMA/KARI/KASA/Roshydromet/Roscosmos documentation, ATBDs, PUGs, Format Control Books, Failure Review Board reports, GAO/OIG/CRS reports, and orbital catalogs. **Never** cite Wikipedia, blogs, or secondary news sites as primary evidence for hardware specs, dates, or policy facts.
2. **Epistemic honesty & archival gaps**: Never fabricate or extrapolate specifications. If a low-level subsystem detail (e.g., proprietary flight CPU/RAM chip part number) is absent from public primary documentation, write `[Archival gap: not reported in public primary documentation]`.
3. **2026 currency & future-mission hedging**: Anchor operational statuses to December 30, 2026 (GOES-19 operational GOES-East since Apr 7, 2025; MTG-S1/Meteosat-13 launched Jul 1, 2025, IRS L1 operational Oct 2026; MTG-I2 launched Aug 27, 2026; FY-4C launched Dec 2025; INSAT-3DS operational; Elektro-L No. 5 launched Feb 12, 2026). Label all future planned parameters (GeoXO 2032+ post-rebaseline, Himawari-10 FY2030, GK-5 2031, etc.) as *preliminary/target baseline as of 2026*.
4. **Beginner-to-expert pedagogy**: Open every major technical domain with a jargon-free, first-principles primer before equations or specs. Place heavy mathematical derivations in `::: {.callout-note collapse="true"}` ("Mathematical Deep Dive") callouts. Expand every acronym on first use per chapter, define every equation symbol with SI units immediately beneath each equation, and register terms in Appendix E.
5. **LaTeX safety**: Escape literal currency dollar signs (`\$` or write `USD 11.9 billion`). Escape `%` and `&` outside math/tables.
6. **Zero grounding redirect URLs**: Never write `vertexaisearch.cloud.google.com/grounding-api-redirect/...` into any file. Always resolve and cite canonical URLs.
7. **Every chapter/appendix media block**: `index.qmd`, every chapter (Ch. 00, Ch. 1–17), and Appendices A–D MUST end with `## Further Reading, Wikipedia, and Video Resources` containing:
   - At least **2 scholarly primary citations** (`[@key]`),
   - **Section-mapped verified `https://en.wikipedia.org/wiki/...` links** (**3+** for numbered chapters and Ch. 00, explicitly mapping every content section to relevant Wikipedia articles), and
   - At least **1–2 verified `https://www.youtube.com/watch?v=...` links** (verified via YouTube oEmbed, annotated with exact oEmbed `author_name` channel and year, diverse across the 7 fleets).
8. **Bibliography workflow**: Authors write per-chapter BibTeX files in `bib/chXX.bib` (or `bib/appX.bib`). Only the coordinator runs `python3 scripts/merge_bib.py` to compile `references.bib`.

---

## 6. Code, Data, and Security Hygiene

1. **Reproducible examples**: All runnable scripts in `code/` must have offline-runnable unit/smoke tests in `tests/test_code_examples.py` passing `pytest -v` without cloud credentials or live network access.
2. **Secret hygiene**: Never commit real or example AWS access keys (`AKIA...`), Google API keys (`AIza...`), or OAuth tokens (`ya29...`). Use `--no-sign-request`, `botocore.UNSIGNED`, or placeholders like `<YOUR_GCP_PROJECT>`.
3. **Incremental `_quarto.yml`**: Only list chapters and appendices in `_quarto.yml` that already exist on disk.

---

## 7. Commit Discipline

Commit at every logical stage (`stage-0a`, `stage-0b`, `stage-1`, ..., `stage-8`) only after:
1. Merging bibliographies (`python3 scripts/merge_bib.py`),
2. Running `python3 scripts/validate_book.py --stage <N> --check-urls`,
3. Running `pytest -v` (when code/data/tests are added or modified),
4. Completing and remediating the dual-model adversarial review (zero open P0/P1),
5. Rendering HTML + PDF cleanly (`quarto render`), and
6. Recording stage events in `LEDGER.md` and validating with `jq -e . LEDGER.md > /dev/null && python3 scripts/append_ledger.py --validate-only`.
