# Stage 2 Multi-Model Adversarial Review (Part II: Chapters 3–5)

**Date:** December 30, 2026  
**Models Used:**
- **Authors:** `Gemini 4 Neon (High)`
- **Adversarial Reviewer A (Technical, Hardware, Avionics, Propulsion, Code, Citations & GCMD):** `Gemini 4 Hydrogen (High)` (READ-ONLY)
- **Adversarial Reviewer B (Pedagogy, Completeness, Academic Style, Media & `BUGS.md`):** `Gemini Helium (High)` (READ-ONLY)

**Summary Counts (Deduplicated):** **2 P0** · **9 P1** · **12 P2** (plus `BUGS.md` `GCMD-022` nuance & `GCMD-024` `Positioning/Navigation` empty fields).

---

## P0 Findings & Dispositions

| ID | Source | Finding | Disposition |
|:---|:---|:---|:---|
| S2-P0-1 | Rev A & B | `code/ch05_global_bus_comparison.py` plotted and averaged **INSAT-1A–1D** `1,185 W` **BOL** power on an **EOL** axis (`fig05`), biasing 3-axis means and contradicting Ch. 5's `COMS-1` specific-power claim. | **FIXED**: Updated `insat_1a_1d` to ISRO's 7-yr EOL spec (`930 W`), regenerated `figures/fig05_global_geo_bus_comparison.png`, updated Ch. 5 means (`spin`: `391 W`, `0.34 W/kg`; `3-axis`: `n=13`, `2,038 W`, `0.74 W/kg`, `9.50 yr`), and updated `tests/test_code_examples.py`. |
| S2-P0-2 | Rev A | Ch. 5 stated INSAT-1D's 1989 crane hook mass as `100 kg` instead of `75 lb (~34 kg)`. | **FIXED** in Ch. 5. |

---

## P1 Findings & Dispositions

| ID | Source | Finding | Disposition |
|:---|:---|:---|:---|
| S2-P1-1 | Rev A & B | `GOES-4–7` designation/mass/power mismatch across Ch. 3 & Ch. 5 (`HS-376` vs `HS-371`, `660 kg` launch cannot hold `399 kg` dry mass, `340 W` vs `364 W` EOL). | **FIXED**: Standardized to **`HS-371`** (`HS-376` heritage), separated GOES-4 (`~660 kg` launch / `~297 kg` dry) from GOES-7 (`~836 kg` launch / `~399 kg` dry), and unified `364 W` EOL in `code/ch05_global_bus_comparison.py` & `fig05`. |
| S2-P1-2 | Rev A | Ch. 3 `L131` attributed `LEON3/LEON4` to MTG, contradicting Ch. 4 (`LEON2-FT`). | **FIXED** in Ch. 3 `L131`. |
| S2-P1-3 | Rev A & B | `GMS-5` bus/mass mismatch (`HS-378` / `746 kg` / `345 kg` vs Ch. 4 `HS-376-derived` / `747 kg` / `344 kg` BOL). | **FIXED** in `code/ch05_global_bus_comparison.py` & `fig05` (`HS-378 (HS-376 der.)`, `747 kg`, `344 kg`). |
| S2-P1-4 | Rev A | `INSAT-3DR` (`2,211 / 956 kg`) and `INSAT-3DS` (`2,275 / 907 kg`) conflated in one row of `code/ch05_global_bus_comparison.py` & Ch. 5 table. | **FIXED**: Split into distinct rows in `code/ch05_global_bus_comparison.py`, `fig05`, and Ch. 5 (`@tbl-ch05-master-bus`), noting margin/residual-propellant accounting. |
| S2-P1-5 | Rev A | Ch. 3 `GOES-8–12` battery prose implied auxiliary packs scaling to `54.5 Ah / 2.29 kWh` (actual FS-1300 packs: `2 × 12 Ah = 24 Ah`, `~1.01 kWh` NiCd). | **FIXED** in Ch. 3: clarified `950 W / 2.29 kWh` in `code/ch03` is a hypothetical full-load benchmark. |
| S2-P1-6 | Rev B | Ch. 5 lacked YouTube videos covering **Fengyun** and **Elektro-L**. | **FIXED**: Added oEmbed-verified Fengyun-4C launch (`poQkRyDat2s`, `SciNews`) and Elektro-L launch (`w4UbvZ3y6nY`, `VideoFromSpace`) videos. |
| S2-P1-7 | Rev B | Missing `[Archival gap: ...]` tags for undisclosed CPU/RAM/SSR/storage on ATS-6, INSAT-1/2/Kalpana, GOMS-1, Arktika-M. | **FIXED** across Ch. 3 and Ch. 5. |
| S2-P1-8 | Rev B | Missing Cheollian platform GCMD link in Ch. 5 synthesis section and missing Korean program-leadership note. | **FIXED**: Added `GEO-KOMPSAT-2B` & `COMS` GCMD links and noted named Korean leadership / `[Archival gap]` status. |
| S2-P1-9 | Rev B | First-use acronym order/expansion gaps (`SK`, `GXI/GXS`, `MAGE-1`, `MIL-STD-1553B`, `ECA+`, `DRT`). | **FIXED** across Ch. 3, Ch. 4, and Ch. 5. |

---

## P2 Findings & Dispositions

- Updated `goes_r` (`GOES-R (16–18)`, `4,128 W` 15-yr EOL) and `mtg_i1` (`1,600 kg` dry) in `code/ch05_global_bus_comparison.py` and annotated `Arktika-M` max load vs EOL. **FIXED.**
- Refined Ch. 5 `Elektro-L No. 1` 2016 commanded drift (`76° E → 14.5° W`) and Oct 2016 comms-loss wording. **FIXED.**
- Standardized Ch. 5 Deep Dive heading to `####`. **FIXED.**
- Added polite pacing + retry/backoff on HTTP `429/503` for Crossref API DOI checks in `scripts/validate_book.py`. **FIXED.**
- Updated `BUGS.md` with `GCMD-022` SWFO program-sponsorship nuance and new `GCMD-024` (`instruments/596a5700-b3fd-4261-b8f8-a054d052e3fe` empty `Short_Name`/`Long_Name`). **FIXED.**
