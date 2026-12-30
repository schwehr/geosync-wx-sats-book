# Stage 4 Dual-Model Adversarial Review & Disposition Log (Part IV: Chapters 8–10)

**Date:** 2026-12-30  
**Scope:**
- `chapters/08-communications-protocols-and-ground-stations.qmd` + `bib/ch08.bib`
- `chapters/09-operations-planning-ground-processing-software.qmd` + `bib/ch09.bib`
- `chapters/10-geolocation-inr-and-map-projections.qmd` + `bib/ch10.bib`
- `code/ch10_geo_projection_and_parallax.py` + `figures/fig10_geo_projection_and_foreshortening.png` + `figures/fig10_cloud_parallax_geometry.png`
- `BUGS.md` (new `GCMD-029`–`GCMD-033`, `PROP-030`–`PROP-031`, `WIKI-013`–`WIKI-015`, `SRC-015`–`SRC-020`, `SW-001`–`SW-009`) & `tests/test_code_examples.py`

**Model Roster (Zero Self-Review per `AGENTS.md` §2):**
- **Authoring model:** `Gemini 4 Neon (High)`
- **Adversarial Reviewer A (Technical, Physics, RF/Link Budget, Geolocation, Code, Citations & GCMD KMS):** `Gemini 4 Hydrogen (High)` (READ-ONLY) — **P0: 3, P1: 6, P2: 3**
- **Adversarial Reviewer B (Pedagogy, Completeness, Academic Style, Media, Cross-Chapter & `BUGS.md`):** `Gemini Helium (High)` (READ-ONLY) — **P0: 1, P1: 7, P2: 8**

---

## P0 Findings & Dispositions (All Resolved)

| ID | Reviewer(s) | File / Location | Issue | Disposition |
|:---|:---|:---|:---|:---|
| S4-P0-1 | B (P0-1) | Ch. 9 L177, 186, 201, 242; Ch. 8 L139 | Attributed **`GHI`** to **`FY-4C`** (and conflated `FY-4B`/`FY-4C` manifests), contradicting Ch. 6/7, `SRC-014`, and WMO OSCAR `fy_4c`. | **FIXED.** Clarified `FY-4B` carries `AGRI`, `GIIRS-2`, `GHI` (no `LMI`); `FY-4C` carries `AGRI`, `GIIRS-3`, `LMI` (no `GHI`). |
| S4-P0-2 | A (P0-1), B (P1-1) | Ch. 8 L176, L254 | Swapped cross-chapter references (`Chapter 9` ↔ `Chapter 10`). | **FIXED.** L176 → `Chapter 10` (CGMS projection); L254 → `Chapter 9` (cloud mirrors/PDA). |
| S4-P0-3 | A (P0-2) | Ch. 8 L222, L236 | Conflated INSAT **DRT** bitrate (`4.8 kbps`) with 19-ch Sounder bitrate (`40 kbps`). | **FIXED.** Updated both prose and `@tbl-dissemination-protocols` to **`4.8 kbps`** (explicitly distinguishing from `40 kbps` Sounder). |
| S4-P0-4 | A (P0-3) | `bib/ch10.bib` L162 | Corrupted author first names (`Maul, Adam`, `Kliche, Christoph`) in duplicate `ch10_raspaud2018`. | **FIXED.** Deleted duplicate `ch10_raspaud2018`; remapped citations to canonical `ch09_raspaud2018pytroll` (`Maul, Alexander`, `Kliche, Christian`). |

---

## P1 Findings & Dispositions (All Resolved)

| ID | Reviewer(s) | File / Location | Issue | Disposition |
|:---|:---|:---|:---|:---|
| S4-P1-1 | A (P1-4) | Ch. 8 L253 | Overstated WCDAS `16.4 m` antenna count (`six` at WCDAS vs. 3 WCDAS + 3 Fairmont). | **FIXED.** Clarified three `16.4 m` dishes at WCDAS (six total across WCDAS and Fairmont). |
| S4-P1-2 | A (P1-5) | Ch. 8 L205, L229 | Listed **EUTELSAT 10B** as active for EUMETCast Europe in 2026 (deactivated July 2024). | **FIXED.** Updated to **Hot Bird 13G (`13° E`)**, noting May–Jul 2024 migration off EUTELSAT 10B. |
| S4-P1-3 | A (P1-6), B (P1-2) | Ch. 8 L256, Ch. 9 L155 | `GOES-West` longitude inconsistency (`137.2° W` vs. `137.0° W` in Ch. 3 & Ch. 10). | **FIXED.** Standardized `GOES-18`/GOES-West to **`137.0° W`** (noting `GOES-17` previously operated at `137.2° W`). |
| S4-P1-4 | B (P1-3) | Ch. 10 L262–263 | `MTG-I1/I2` row mislabeled `9.5° E` RSS as `IODC`; `MSG` row swapped `Meteosat-9`/`-10` slots. | **FIXED.** Corrected `MTG-I1/I2` to `0.0° (FDSS) / 9.5° E (Europe RSS)` and reordered `MSG` to `45.5° E (IODC) / 0.0° / 9.5° E (RSS)`. |
| S4-P1-5 | B (P1-4) | Ch. 9 L274 | `"IMD AWIPS/GTS feeds"` (AWIPS is NOAA/NWS, not IMD). | **FIXED.** Replaced with `"IMD IMDPS / GTS feeds"`. |
| S4-P1-6 | B (P1-5) | Ch. 10 L94 | `GPS` acronym collision (`Ground Processing System (GPS/PGS)`). | **FIXED.** Renamed to `Ground System / Product Generation System (GS/PGS)`. |
| S4-P1-7 | A (P1-7) | Ch. 10 L338 | Vicente et al. (2002) residual overstated (`< 1–50 m` vs. `0.008–0.060 m`). | **FIXED.** Updated to `< 0.1 m at mid-latitudes for 15 km cloud tops` (`0.008–0.060 m` verified). |
| S4-P1-8 | A (P1-8) | `bib/ch08–10.bib` | 5 duplicate BibTeX entries (`raspaud2018`, `hassell2017`, `jma_hsd`, `cgms03`, `kma_nmsc`). | **FIXED.** Deduplicated all 5 into canonical keys; `references.bib` reduced from `271` to **`266` unique entries**. |
| S4-P1-9 | A (P1-9), B (P1-6) | `BUGS.md` `GCMD-032`, `GCMD-033`, `PROP-030` | `GCMD-032` mischaracterized `"Organisation"` as informal; `GCMD-033`/`PROP-030` claimed `STAC` absent from all KMS schemes. | **FIXED.** Corrected `GCMD-032` (official treaty spelling vs. shortened `Long_Name`) and clarified `STAC` exists in `rucontenttype` (`118a19f2-ea68-400d-b139-4c32632e2602`). |
| S4-P1-10 | B (P1-7) | Ch. 8–10 | Selected acronyms expanded slightly after first use or missing expansions. | **PARTIALLY FIXED / NOTED.** Expanded `LEOSAR`/`MEOSAR` in Ch. 8 and fixed `GPS` collision in Ch. 10; remaining minor table/agency acronyms tracked for Stage 8 global glossary/acronym sweep alongside Appendix E. |

---

## P2 Findings & Dispositions

- **Standardized `MSU-GS`** expansion across Ch. 8, Ch. 9, and Ch. 10 to `Multispectral Scanning Unit–Geostationary (MSU-GS)` (matching Ch. 6).
- **Ch. 8 Worked Example 2**: Fixed FSPL `188.70` → `188.77 dB` at `1.7 GHz` and updated ITU-R P.838-3 circular-polarization `26.5 GHz` rain fade (`k=0.1772, α=0.9613`, `γ_R=3.91 dB/km`, `19.6 dB` over `5 km`).
- **Ch. 8 `Radiofax` & `FERHRI`**: Added inline caveat noting `Radiofax` omits satellite WEFAX (logged in `WIKI-015`) and noting `RU/ROSHYDROMET/FERHRI` is a regional proxy (`SRC Planeta` absent per `PROP-020`).
- **Ch. 9**: Added **Leuk, Switzerland** to EUMETSAT ground stations; added `HRIT` to KMA table row; clarified Russia time-zone wording across Ch. 8/9; added empirical unit (`km kg m^-2`) to IADC `1,000` constant; added `STAC` `rucontenttype` GCMD link; added hedged 2026 next-gen ground note (`GeoXO`, `Himawari-10`, `GK-5`).
- **Ch. 10**: Added hedged 2026 next-gen INR note; tightened colloquial prose/exclamation marks; nudged **Miami** label in `fig10_cloud_parallax_geometry.png` and regenerated both figures.

**Open P0/P1 remaining:** `0` (all blocking items resolved and verified).
