# Stage 0b Multi-Model Adversarial Review

**Date:** December 30, 2026  
**Models Used:**
- **Author / Coordinator:** `Gemini 4 Neon (High)`
- **Adversarial Reviewer A (Technical, Physics, GCMD KMS, Validator & Build):** `Gemini 4 Hydrogen (High)` (READ-ONLY)
- **Adversarial Reviewer B (Pedagogy, Completeness, Academic Style, Media & `BUGS.md`):** `Gemini Helium (High)` (READ-ONLY)

**Summary Counts (Deduplicated):** **5 P0** · **9 P1** · **9 P2** (plus 4 new GCMD defects `GCMD-015`–`GCMD-018` and §3/§4 seeds added to `BUGS.md`).

---

## P0 Findings & Dispositions

| ID | Source | Finding | Disposition |
|:---|:---|:---|:---|
| S0-P0-1 | Rev A | `MD_LINK_URL_RE` in `scripts/validate_book.py` truncated balanced parenthetical Wikipedia URLs (e.g., `Himawari_(satellite)`), causing false HTTP 404 failures and double-counting. | **FIXED**: Rewrote `MD_LINK_URL_RE` and `URL_RE` extraction using balanced-parenthesis matching. |
| S0-P0-2 | Rev A | Dead URLs in `bib/ch00.bib` (`wmo_wigos2040` Knowledge Hub path and `noaa_goes19_ops` `/goes-east` path returned HTTP 404). | **FIXED**: Replaced with verified live URLs (`https://library.wmo.int/idurl/4/57028` and `https://www.nesdis.noaa.gov/our-satellites/currently-flying/geostationary-satellites`). |
| S0-P0-3 | Rev A | Nonexistent Elsevier book container DOI `10.1016/C2017-0-02380-5` in `bib/index.bib` (`goodman2020goesr`) returned HTTP 404 from Crossref; `validate_book.py` did not check `doi = {...}` fields. | **FIXED**: Removed broken container DOI (cited Elsevier ScienceDirect URL + ISBN); added Crossref API DOI validation to `scripts/validate_book.py`. |
| S0-P0-4 | Rev A | `check_single_url()` in `scripts/validate_book.py` failed on valid URLs returning HTTP 404 to `HEAD` (`cmr.earthdata.nasa.gov/kms/`, `library.wmo.int`) and `journals.ametsoc.org` HTTP 405 bot protection. | **FIXED**: Added GET `-r 0-0` fallback for `403/404/405/501` on `HEAD` and included `405` among publisher bot-protection warnings. |
| S0-P0-5 | Rev B | Wrong UUID in `BUGS.md` `GCMD-011` (`...4288a` instead of `20950d05-0365-4984-9d9c-2c7845b4611a` for `GEO-KOMPSAT-2B`). | **FIXED**: Corrected UUID in `BUGS.md`. |
| S0-P0-6 | Rev B | User prompt asks for Wikipedia & YouTube links *per section*; `ch00` had only 3 unmapped Wikipedia links and 2 videos (GOES/MTG only). | **FIXED**: Strengthened `AGENTS.md` §5.7 to require explicit section-mapped Wikipedia + YouTube links (and Himawari/global diversity) in `## Further Reading, Wikipedia, and Video Resources` covering every content section of each chapter. |

---

## P1 Findings & Dispositions

| ID | Source | Finding | Disposition |
|:---|:---|:---|:---|
| S0-P1-1 | Rev A | Himawari-10 payloads mislabeled `GHI + GHIS` in `index.qmd`, `BUGS.md`, and `fetch_gcmd_kms.py`; actual payloads are **GHMI** (*Geostationary Himawari Imager*) and **GHMS** (*Geostationary Himawari Sounder*). | **FIXED** across `index.qmd`, `BUGS.md`, and `fetch_gcmd_kms.py`. |
| S0-P1-2 | Rev A | 2026 fleet table in `index.qmd` omitted Meteosat-11 RSS `9.5° E`, FY-2G/2H `S-VISSR`, FY-4A/FY-2G Oct 2026 EOL notes, INSAT-3D Oct 2024 end of primary ops / `129.5° E` relocation, and SWFO-L1 renaming to `SOLAR-1` (Jun 10, 2026). | **FIXED** in `index.qmd` and `ch00`. |
| S0-P1-3 | Rev A & B | Missing primary citations for INSAT-3D/3DR/3DS, FY-4C, MTG-I2, Himawari-10, and Elektro-L No. 5 in `index.qmd` / `ch00`. | **FIXED**: Added verified WMO OSCAR entries (`fy_4c`, `insat_3ds`, `himawari_10`, `mtg_i2`, `geo_kompsat_2a`) in `bib/index.bib` and cited them inline. |
| S0-P1-4 | Rev A & B | Severe unexpanded acronym wall in `index.qmd` `@tbl-global-geo-fleet` and `ch00` `@tbl-use-cases` (including `FY 2030` vs `FY-4C` and `GHI` collisions, undefined $\omega_\oplus$, `LEO`/`VAAC` used before expansion, and beginner terms unglossed). | **FIXED**: Added concise acronym legends & plain-language glosses, defined $\omega_\oplus$, fixed expansion order and `AERONET` casing. |
| S0-P1-5 | Rev A & B | `Table @tbl-use-cases` doubled label to "Table Table 1". | **FIXED**: Changed to `@tbl-use-cases`. |
| S0-P1-6 | Rev B | Roadmap in `ch00` under-specified per-part key people/companies, community research, TT&C command uplinks, mission planning/ground processing software, Landsat's terrestrial influence, station-keeping/thermal/RTOS details, App. A telemetry decoding, and App. B full retired history. | **FIXED** in `ch00`. |
| S0-P1-7 | Rev A & B | Off-target GCMD keyword selections in `ch00` (e.g., `SEA SURFACE TEMPERATURE`, `PRECIPITATION`, `CLIMATE INDICATORS` where absent from subsection prose). | **FIXED**: Replaced with tightly matched verified KMS v25.5 UUIDs per subsection. |
| S0-P1-8 | Rev B | YouTube channel misattribution (`wpGWchBX514` is `NOAASatellites`, not `Space.com`) and narrow GOES/MTG-only video diversity. | **FIXED**: Corrected channel attribution and added Bureau of Meteorology Himawari video (`mIr65sJeDtg`). |
| S0-P1-9 | Rev A & B | Validator & script loopholes: missing `_quarto.yml` check, weak `**NASA GCMD Keywords:**` line check, fenced code not stripped before `GKV_ANY_RE`, App. D omitted from citation check, misleading `FY-2[A-H]` audit regexes, and `BUGS.md` GCMD-006/012/014 cleanup. | **FIXED** in `scripts/validate_book.py`, `scripts/fetch_gcmd_kms.py`, and `BUGS.md`. |

---

## P2 Findings & Dispositions

- Updated `_quarto.yml` subtitle to `(1966–2040+)` (aligning with WIGOS 2040 and MTG through 2040s). **FIXED.**
- Added trailing-newline guard in `scripts/append_ledger.py`. **FIXED.**
- Updated `validate_book.py` word-count to strip YAML/URLs/UUIDs and `fr_cites` to strip inline code/emails. **FIXED.**
- Added `ID` column (`PROP-001`…) to `BUGS.md` §2 and split/expanded `GCMD-006`, `GCMD-012`, `GCMD-014`, plus added `GCMD-015`–`GCMD-018` and initial §3/§4 findings. **FIXED.**
- Mentioned all three cloud platforms (GEE, Planetary Computer, AWS NODD) consistently in `index.qmd`. **FIXED.**
- Incorporated Reviewer B's 10 additional essential topics (orbital debris/passivation/IADC, RF encroachment/SDLS cybersecurity, ITAR/EAR export controls, AIT/TVAC/GTO→GEO, RTTOV/CRTM, SI uncertainty/image artifacts, Global South/VLab, FAIR/STAC/CLASS, NewSpace/hosted payloads, AI verification benchmarks) into the authoring briefs for Chapters 1–16. **ACCEPTED.**
