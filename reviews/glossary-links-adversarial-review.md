# Dual-Model Adversarial Review — Appendix E Glossary External Links

- **Date:** 2026-12-30 (post-stage-8 enhancement)
- **Scope:** `appendices/E-glossary-acronyms.qmd` (576 entries: 569 substantive, 7 pure cross-reference stubs), `appendices/D-code-reproducibility-and-gcmd-index.qmd`, `README.md`
- **Author model:** `Gemini 4 Neon (High)`
- **Reviewer A (Technical, GCMD KMS v25.5, Semantic Accuracy & Collision Audit, READ-ONLY):** `Gemini 4 Hydrogen (High)` — P0: 0, P1: 3 groups, P2: 7
- **Reviewer B (Completeness, Pedagogy, Academic Style, Wiktionary/Wikipedia Sense Check & Formatting, READ-ONLY):** `Gemini Helium (High)` — P0: 5, P1: 4, P2: 2

## Dispositions

| ID | Source | Entry / Location | Finding | Disposition |
|:---|:---|:---|:---|:---|
| GL-P0-1 | B (P0-1), A (P2-7) | `Foreshortening` | Wikipedia `Perspective_(graphical)` is artistic linear perspective, not satellite limb geometry. | **FIXED.** Removed Wikipedia link. |
| GL-P0-2 | B (P0-2) | `GOES-R` | Wikipedia `GOES-16` covers one satellite rather than the four-satellite series. | **FIXED.** Updated to `Geostationary_Operational_Environmental_Satellite#GOES-R_Series`. |
| GL-P0-3 | B (P0-3) | `Limb Darkening` | Wikipedia/Wiktionary describe stellar limb darkening rather than Earth IR weighting-function shift. | **FIXED.** Added explicit analogy note: *(analogous to stellar limb darkening; see Ch. 1, Ch. 10)*. |
| GL-P0-4 | B (P0-4) | `RF` | Wiktionary `radio_frequency` states *"3 kHz and 300 MHz"* (1,000x error vs. 300 GHz). | **FIXED.** Removed Wiktionary link; noted in Appendix E intro; retained Wikipedia `Radio_frequency`. |
| GL-P0-5 | B (P0-5), A (P1-3) | `ABI`, `CTE`, `EIRP`, `FCI`, `GLM`, `IMERG`, `LWIR`, `MIR / MWIR`, `MON-3`, `MSG`, `MTG / MTG-I / MTG-S`, `NIR`, `SWIR`, `TIR` | Drifted/missing Wikipedia `#section` anchors (verified via `action=parse&prop=sections` and HTML `id=` check). | **FIXED.** Updated to exact current headings (`ABI` -> `#Advanced_Baseline_Imager_(ABI)`, `CTE` -> `#Coefficients`, `EIRP` -> `#Definitions`, `FCI`/`MTG` -> `#Third_Generation_(%22MTG%22)`, `MSG` -> `#Second_Generation_(%22MSG%22)`, `GLM` -> `#Geostationary_Lightning_Mapper_(GLM)`, `IMERG` -> `#Precipitation_data_sets`, `MON-3` -> `#Use_as_a_rocket_propellant`, IR bands -> `#Regions`). |
| GL-P1-1 | A (P1-1) | `FGGE`, `GARP`, `ERA5`, `GFS`, `Inclination`, `Attitude`, `DCC`, `SPOT` | Missed exact, non-colliding NASA GCMD KMS v25.5 concepts. | **FIXED.** Added all verified UUIDs (`projects/924de2fe-...`, `platforms/931c9090-...`, `platforms/53b3429a-...`, `sciencekeywords/025d666e-...`, `sciencekeywords/edbca82e-...`, `sciencekeywords/879cccd4-...`, `platforms/5615d18d-...`). |
| GL-P1-2 | A (P1-2), B (P1-6) | `ADT`, `DCC`, `FGGE`, `HTS`, `VHTS`, `LWP`, `MFG`, `OOS`, `POD`, `SPOT`, `SRP`, `Water-Vapor (WV) Band` | Missed exact/relevant Wikipedia (and Wiktionary `water vapor`) links. | **FIXED.** Added all verified links (`Dvorak_technique`, `Cumulonimbus_cloud`, `Global_Atmospheric_Research_Program`, `High-throughput_satellite`, `Liquid_water_path`, `Meteosat#First_Generation`, `On-orbit_satellite_servicing`, `Orbit_determination`, `SPOT_(satellite)`, `Radiation_pressure`, `Water_vapor`, Wiktionary `water_vapor`). |
| GL-P1-3 | B (P1-7), A (P2-3, P2-6) | `CCOR`, `EWS-G`, `OLI / OLI-2`, `SEP`, `SNS / SQS`, `TIRS / TIRS-2`, `TM` | Incomplete single-target links on compound entries. | **FIXED.** Added explicitly labeled links for both/all members (`CCOR-1`/`CCOR-2`, `GOES-19`/`SOLAR-1`, `GOES-13`/`14`/`15`, `OLI`/`OLI-2`, `SEP`/`particles`, `SNS`/`SQS`, `TIRS`/`TIRS-2`, `Landsat 8`/`9`, `TM`/`Telemetry`). |
| GL-P1-4 | B (P1-8), A (P2-7) | `GraphCast`, `NSOF`, `WIGOS`, `LVLH` | Generic/approximate parent fallbacks lacking dedicated topic sections. | **FIXED.** Removed generic `Google_DeepMind`, `NOAA` (`WIKI-014`), `WMO`, and ENU/NED `Local_tangent_plane_coordinates` links. |
| GL-P1-5 | B (P1-9) | Appendix E intro (L3) | Legend clarity on React SPA viewer, parent-section links, labeled compound links, stubs, and deliberate omissions. | **FIXED.** Expanded intro legend concisely. |
| GL-P2-1 | A (P2-1), B (P2-10) | Appendix D (`@tbl-appD-gcmd-schemes`, L135, L150) & `README.md` (L18) | Stale pre-Appendix-E GCMD counts (`1,183` / `407`). | **FIXED.** Refreshed to exact disk totals across all 24 `.qmd` docs: **`1,337` total links / `461` unique `(scheme, uuid)` pairs**. |
| GL-P2-2 | Self-check | `GMS`, `IDL`, `NISAR`, `Zarr` | Re-run regex `[^)]+` failed to strip old URLs containing balanced parentheses, temporarily duplicating suffixes. | **FIXED.** Restored pristine `appendices/E-glossary-acronyms.qmd` and re-ran cleanly; verified 0 duplicate URLs and 0 missing middots across all 576 entries. |

## Post-Remediation Totals (Appendix E)

- **154** verified NASA GCMD KMS v25.5 links
- **119** verified English Wiktionary links
- **363** verified English Wikipedia links
- **387 / 569** substantive entries linked (**41** with all 3 sources; **182** intentionally unlinked; **7** pure cross-reference stubs)
- **0** open P0 or P1 findings
