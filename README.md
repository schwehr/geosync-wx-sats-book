# Geosynchronous Weather Satellites

***Politics, Engineering, Data Systems, and Global Earth Observation (1966–2040+)***

An academic, beginner-to-expert Quarto reference book covering the entirety of weather satellites in geosynchronous orbit — **GOES** (ATS/SMS/GOES-1–19 & GeoXO), **Meteosat** (MFG/MSG/MTG), **Himawari** (GMS/MTSAT/Himawari-8/9/10), **Fengyun** (FY-2/FY-4), **INSAT-3D** (and INSAT/Kalpana/3DR/3DS), **Cheollian** (COMS/GK-2A/2B/5), and **Elektro-L** (GOMS/Elektro-L No. 1–5 + Arktika-M HEO) — anchored to **December 30, 2026**.

**Author:** Kurt Schwehr · **Status:** **Publication Release v1.0** (`2026-12-30`, all 8 stages reviewed & verified)

## Release Metrics (Verified December 30, 2026)

| Metric | Verified Value | Details |
|:---|:---|:---|
| **Manuscript documents** | **24** `.qmd` files | Preface (`index.qmd`), **18 chapters** (Ch. 00–17, Parts 0–VI), **5 appendices** (A–E) |
| **Scale** | **~196,000** source words | **227,000+** words in compiled PDF; 32 collapsible deep-dive callouts; 67 `[Archival gap]` disclosures |
| **HTML edition** | **24** `.html` pages | `_book/index.html` (+ chapters, appendices, and 12 synced figures) |
| **PDF edition** | **606 pages** (~9.3 MiB) | `_book/geosync-weather-sats.pdf` (Letter, `LuaHBTeX 1.24.0`, `scrbook`, zero `??` refs) |
| **Bibliography** | **521** unique entries | **249** Crossref-verified unique DOIs compiled from **23** `bib/*.bib` files |
| **NASA GCMD KMS v25.5** | **1,183** verified links | **407** unique `(scheme, uuid)` pairs validated against **14,130** concepts (11 schemes) |
| **Live CelesTrak catalog** | **87** SATCAT / **47** TLEs | `data/satcat_geo_weather.json` & `data/tle_geo_weather.txt` (1966–2026, incl. Alpha-5 `MTG-I2`) |
| **Reproducible code & figures** | **12** Python + **1** GEE JS | **9,347** lines in `code/`, **1,417** lines in `scripts/`, **12** publication PNG figures |
| **Offline test suite** | **14/14** passing | `tests/test_code_examples.py` (zero live network or cloud credentials required) |
| **`BUGS.md` defect registry** | **156** unique entries | Sec 1 GCMD: **43** · Sec 2 Proposed: **39** · Sec 3 Wikipedia: **22** · Sec 4 Sources: **32** · Sec 5 Software/Cloud: **20** |
| **Audit & review trail** | **9** stage reviews | Dual-model read-only reviews (`reviews/stage-0..8`) + strict JSONL `LEDGER.md` |

## Repository Structure

- `LEDGER.md`: Append-only strict JSONL audit log of prompts, deep topic analyses, decisions, subagent drafts, multi-model adversarial reviews, remediations, verifications, and commits.
- `AGENTS.md`: Binding operational governance protocol (multi-model non-self-review, GCMD KMS v25.5 verification, `BUGS.md` logging, epistemic standards, secret hygiene).
- `BUGS.md`: 156 verified defects, discrepancies, and proposed vocabulary additions across NASA GCMD KMS v25.5, Wikipedia, primary agency sources, and software/cloud catalogs.
- `_quarto.yml` & `index.qmd`: Quarto book configuration and preface.
- `chapters/`: Chapters 00–17 across Parts 0–VI (Physics & Politics, Spacecraft Buses, Sensor Hardware, Comms/Ops/Geolocation, Cloud/Software/Algorithms, Comparisons/Landsat Legacy/WMO/People).
- `appendices/`: Appendix A (DIY Ground Station), B (Historical Orbital Catalog), C (Spectral/Sensor Master Tables), D (Code Reproducibility & GCMD Index), E (576-Entry Glossary & Acronyms).
- `bib/` & `references.bib`: Per-chapter BibTeX fragments compiled deterministically by `scripts/merge_bib.py`.
- `data/`: Live NASA GCMD KMS v25.5 snapshot (`data/gcmd/`) and CelesTrak orbital catalogs (`satcat_geo_weather.json`, `tle_geo_weather.txt`).
- `code/`, `figures/`, & `tests/`: Standalone reproducible Python/GEE scripts, 12 generated PNG figures, and offline `pytest` verification.
- `scripts/`: Governance, KMS lookup, CelesTrak harvesting, bibliography merging, and validation utilities.
- `reviews/`: Multi-model adversarial review reports (`stage-0` through `stage-8-final-audit.md`).

## Build & Verification

```bash
jq -e . LEDGER.md > /dev/null && python3 scripts/append_ledger.py --validate-only
python3 scripts/merge_bib.py --check
python3 scripts/validate_book.py --stage all --check-urls
pytest -v
quarto render
```

## Highlights of Key Technical & Empirical Contributions

- **Live December 30, 2026 operational currency**: GOES-19 operational GOES-East (Apr 7, 2025), MTG-S1/Meteosat-13 IRS L1 operational (Oct 13, 2026), MTG-I2 commissioning (Aug 27, 2026), FY-4C (Dec 26, 2025; 19-ch AGRI, GIIRS-3, restored LMI, no GHI), INSAT-3DR/3DS, Elektro-L No. 5 (Feb 12, 2026), and GeoXO's April 2026 rebaseline (`GAO-26-107739`).
- **Verified projection & cloud-catalog traps**: Pure-NumPy WGS84/GRS80 CGMS `+proj=geos` (`sweep='x'` vs. `sweep='y'`, cross-checked to `1.86e-9 m` against `pyproj 3.7.2`), live GEE `GOES-18` timestamp copy & stale `GridSat-B1`, Microsoft Planetary Computer inverted `proj:bbox`, CelesTrak Alpha-5 6-digit NORAD `MTG-I2` (`100530`) TLE cutoff, and NOAA GOES-R L-band GRB (`1686.6 MHz`) vs. HRIT/EMWIN (`1694.1 MHz` linear vertical).
