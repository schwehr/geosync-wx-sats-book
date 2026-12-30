# Stage 7 Dual-Model Adversarial Review & Disposition Log (Appendices A–E & CelesTrak Catalog)

**Date:** 2026-12-30  
**Scope:**
- `scripts/fetch_celestrak_geo.py`, `data/satcat_geo_weather.json` (87 records), `data/tle_geo_weather.txt` (47 live TLEs)
- `appendices/A-diy-ground-station.qmd` + `bib/appA.bib` + `code/appA_diy_link_budget_and_pointing.py` + `figures/figA_diy_link_budget_elevation.png`
- `appendices/B-orbital-catalog.qmd` + `bib/appB.bib` + `code/appB_orbital_catalog_analysis.py` + `figures/figB_geo_constellation_timeline_and_slots.png`
- `appendices/C-spectral-sensor-master-tables.qmd` + `bib/appC.bib`
- `appendices/D-code-reproducibility-and-gcmd-index.qmd` + `bib/appD.bib`
- `appendices/E-glossary-acronyms.qmd`
- `BUGS.md` (`PROP-039`, `WIKI-022`, `SRC-027..032`, `SW-019..020`, `PROP-013`) & `tests/test_code_examples.py`

**Model Roster (Zero Self-Review per `AGENTS.md` §2):**
- **Authoring model:** `Gemini 4 Neon (High)`
- **Adversarial Reviewer A (Technical, RF/Pointing Math, CelesTrak Orbital Data, Sensor Specs, Metrics, Citations & GCMD KMS):** `Gemini 4 Hydrogen (High)` (READ-ONLY) — **P0: 0, P1: 6, P2: 4**
- **Adversarial Reviewer B (Pedagogy, Safety, Completeness, Style, Media, Figures & `BUGS.md`):** `Gemini Helium (High)` (READ-ONLY) — **P0: 0, P1: 3, P2: 7**

*(Zero P0s across all five Appendices A–E!)*

---

## P1 Findings & Dispositions (All Resolved)

| ID | Reviewer(s) | File / Location | Issue | Disposition |
|:---|:---|:---|:---|:---|
| S7-P1-1 | B (P1-1) | App. A L20, L38, L77 | Internal RF contradiction instructing builders to mount an **RHCP** helix on a parabolic dish for Elektro-L (single reflection reverses RHCP → LHCP). | **FIXED.** Standardized L20, L38, and L77 to **LHCP-wound helix (facing a parabolic reflector)**; noted RHCP applies only to direct sky-facing without reflector. |
| S7-P1-2 | A (P1-1) | App. E L261 | `HimawariCast` misstated as `"commercial Ku-band/C-band DVB-S2"`. | **FIXED.** Corrected to **`C-band (4148 MHz, JCSAT-2B at 154.0° E) DVB-S2`**. |
| S7-P1-3 | B (P1-2) | `BUGS.md` `PROP-013` | Stale `Geostationary High-Speed Imager (FY-4B/C)`. | **FIXED.** Updated to `(FY-4B; FY-4E planned)`. |
| S7-P1-4 | A (P1-2..6), B (P1-3) | App. D L5, 56, 75, 89–90, 97, 103, 118, 135–152, 178–187, 210 | Stale pre-Stage-7 counts (`9,152`/`1,411`/`446`/`12 tests`/`146 BUGS`/`939 & 392 GCMD`). | **FIXED.** Refreshed to exact disk values: **`9,174` lines (`code/`), `1,417` lines (`scripts/`), `510` lines / `14` tests (`tests/`), `156` `BUGS.md` entries, `1,183` total / `407` unique GCMD links across all 24 docs**. |

---

## P2 Findings & Dispositions

- **App. A**: Aligned `1.2 m` dish margins (`+1.86 dB` at `5°`, `+3.03 dB` at `15°`, `+5.4 to +8.4 dB` over `5°–85°`) and clarified Panel (d) orange `3.8–4.5 m` GRB band includes `5°` el. spec & weather margin.
- **App. B**: Aligned `METEOSAT-10` longitude (`0.3° E`), removed inline backticks from `SMS 1/2` `St` column `—`, and clarified `figB` Panel (a) excludes pre-launch cleanroom loss `FY-2 (01)`.
- **App. E**: Added `GOES-14 (EWS-G3)` and `EWS-G1` retirement note; moved `FDCF` above `FD / FDSS`.

**Open P0/P1 remaining:** `0`.
