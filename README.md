# Geosynchronous Weather Satellites: Academic Reference Book

An academic, beginner-to-expert reference covering the entirety of weather satellites in geosynchronous orbit — **GOES** (ATS/SMS/GOES-1–19 & GeoXO), **Meteosat** (MFG/MSG/MTG), **Himawari** (GMS/MTSAT/Himawari-8/9/10), **Fengyun** (FY-2/FY-4), **INSAT-3D** (and INSAT/Kalpana/3DR/3DS), **Cheollian** (COMS/GK-2A/2B/5), and **Elektro-L** (GOMS/Elektro-L No. 1–5) — current as of **December 30, 2026**.

## Status

In active staged construction under `AGENTS.md` and `LEDGER.md` governance.

## Repository Structure

- `LEDGER.md`: Append-only strict JSONL log of all prompts, deep topic analyses, decisions, subagent runs, adversarial reviews, verifications, and commits.
- `AGENTS.md`: Binding governance protocol for AI agents and contributors.
- `BUGS.md`: Verified defects and discrepancies in NASA GCMD KMS v25.5, proposed new GCMD keywords, Wikipedia entries, primary agency sources, and software/cloud catalogs.
- `_quarto.yml` & `index.qmd`: Quarto book configuration and preface.
- `chapters/`: Chapters across Parts 0–VI.
- `appendices/`: Appendices A–E (DIY Ground Station, Complete Orbital Catalog, Spectral/Sensor Master Tables, Reproducibility & GCMD Index, Glossary).
- `bib/` & `references.bib`: Per-chapter BibTeX fragments compiled by `scripts/merge_bib.py`.
- `data/gcmd/`: Live NASA GCMD KMS v25.5 CSV snapshots and `index.json` used to validate every `gkv-keyword.earthdatacloud.nasa.gov` link.
- `code/`, `figures/`, & `tests/`: Reproducible Python/GEE scripts, generated figures, and offline `pytest` verification.
- `scripts/`: Governance, KMS lookup, bibliography, orbital catalog, and validation utilities.
- `reviews/`: Multi-model adversarial review reports for each construction stage.

## Build & Verification

```bash
python3 scripts/merge_bib.py
python3 scripts/validate_book.py --stage all --check-urls
pytest -v
quarto render
```
