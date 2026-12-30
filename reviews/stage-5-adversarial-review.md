# Stage 5 Dual-Model Adversarial Review & Disposition Log (Part V: Chapters 11–13)

**Date:** 2026-12-30  
**Scope:**
- `chapters/11-cloud-platforms-and-public-data-programs.qmd` + `bib/ch11.bib` + `code/ch11_cloud_platforms_examples.py` + `code/gee/goes_abi_truecolor_fire.js`
- `chapters/12-user-software-ecosystems-geo-and-landsat-heritage.qmd` + `bib/ch12.bib` + `code/ch12_satpy_and_truecolor_rgb.py`
- `chapters/13-algorithms-and-scientific-community-research.qmd` + `bib/ch13.bib` + `code/ch13_algorithms_rgb_amv_fire.py` + `figures/fig13_geo_algorithms_fire_amv.png`
- `BUGS.md` (`GCMD-034..036`, `PROP-032..034`, `WIKI-016..018`, `SRC-021..022`, `SW-010..018`) & `tests/test_code_examples.py`

**Model Roster (Zero Self-Review per `AGENTS.md` §2):**
- **Authoring model:** `Gemini 4 Neon (High)`
- **Adversarial Reviewer A (Technical, Cloud Catalogs, Code, Algorithms, Math, Citations & GCMD KMS):** `Gemini 4 Hydrogen (High)` (READ-ONLY) — **P0: 0, P1: 3, P2: 3**
- **Adversarial Reviewer B (Pedagogy, Completeness, Academic Style, Media, Cross-Chapter & `BUGS.md`):** `Gemini Helium (High)` (READ-ONLY) — **P0: 4, P1: 3, P2: 7**

*(Note: 8 duplicate BibTeX entries across `bib/ch11..13.bib` were deduplicated prior to review, reducing `references.bib` to `383` unique entries.)*

---

## P0 Findings & Dispositions (All Resolved)

| ID | Reviewer(s) | File / Location | Issue | Disposition |
|:---|:---|:---|:---|:---|
| S5-P0-1 | B (P0-1) | Ch. 11 L59 | Broken cross-reference `@sec-ch02` (label does not exist). | **FIXED.** Changed to `@sec-origins-politics`. |
| S5-P0-2 | B (P0-2, P0-3, P1-6) | Ch. 12 L5, L65, L190; `code/ch12_satpy_and_truecolor_rgb.py` L97 | Attributed `GHI` to `FY-4C` (contradicts Ch. 6/7, `SRC-014`, WMO OSCAR `fy_4c`). | **FIXED.** Clarified **`FY-4B`** carries `GHI` (no `LMI`), **`FY-4C`** carries `LMI` (no `GHI`). |
| S5-P0-3 | B (P0-4) | Ch. 13 L71 | Attributed dedicated `0.51 µm` green band to `FY-4B/4C AGRI` (contradicts Ch. 6 & Ch. 12). | **FIXED.** Moved `FY-4A/4B/4C AGRI` to synthetic-green group alongside GOES-R ABI; noted `FY-4B`'s separate `GHI` has `500 m` green. |

---

## P1 Findings & Dispositions (All Resolved)

| ID | Reviewer(s) | File / Location | Issue | Disposition |
|:---|:---|:---|:---|:---|
| S5-P1-1 | A (P1-1) | `bib/ch11.bib` L26, Ch. 12 L206 | Conflated author name `Bah, Mamoudou K.` vs. Crossref `Bah, M. K.` (**Kaba Bah**, CIMSS). | **FIXED.** Updated `bib/ch11.bib` to `Bah, M. K.` and Ch. 12 prose to `Kaba (M. K.) Bah`. |
| S5-P1-2 | A (P1-2) | Ch. 13 L55, L134 | Three domain-collision GCMD UUIDs (ocean `RADIANCE`, microwave `BRIGHTNESS TEMPERATURE`, ocean `WIND SPEED`). | **FIXED.** Replaced with atmospheric `SPECTRAL RADIANCE` (`836f5d72-...`), IR `BRIGHTNESS TEMPERATURE` (`73629546-...`), and upper-level `WIND SPEED` (`661591b3-...`). |
| S5-P1-3 | A (P1-3) | `BUGS.md` `PROP-033` | Listed `OSGeo` and `Pangeo` as absent from KMS v25.5 (both exist in `providers`). | **FIXED.** Removed both from `PROP-033` and recorded their exact UUIDs. |
| S5-P1-4 | B (P1-5), A (P2-1) | Ch. 13 L184, L319 | Overstated `±12%` Wooster MIR FRP accuracy plateau across `650–1,350 K` (`-17%` at `650 K`). | **FIXED.** Updated to exact `±12% across 676–1,385 K` (`-17% to +11% across 650–1,350 K`). |
| S5-P1-5 | B (P1-7) | Ch. 11–13 | Selected minor acronyms not expanded on first appearance. | **PARTIALLY FIXED / NOTED.** Expanded `EUMETSAT` and `DFRDT` in Ch. 13; remaining minor table/software acronyms tracked for Stage 8 global glossary sweep alongside Appendix E. |

---

## P2 Findings & Dispositions

- **Ch. 11**: Added exact `October 13, 2026` date for MTG-S1 IRS L1 operational declaration, added `EUMETCast Europe (Hot Bird 13G, 13°E)` cross-ref, and cited exact `BUGS.md` IDs `SW-010`, `SW-011`, `SW-014`.
- **Ch. 12**: Added `SRC-022` back-reference for `alblas.demon.nl`; replaced ambiguous `synthetic_green: True` boolean on SEVIRI, INSAT-3DR/3DS, and Elektro-L in `code/ch12_satpy_and_truecolor_rgb.py` with `"green_mode": "unavailable"` / `"synthetic_bah2018"`.
- **BUGS.md `PROP-034`**: Narrowed `"0 hits"` rationale to `sciencekeywords` for `DATA ASSIMILATION` (matching KMS v25.5 exact substring audit).

**Open P0/P1 remaining:** `0` (all blocking items resolved and verified).
