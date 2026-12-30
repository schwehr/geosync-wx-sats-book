# BUGS.md — Verified Defects, Discrepancies, and Proposed NASA GCMD Additions

This document logs verified issues discovered during the research, authoring, code testing, and multi-model adversarial review of ***Geosynchronous Weather Satellites: Politics, Engineering, Data Systems, and Global Earth Observation***. All entries are anchored to verifiable evidence (UUIDs, URLs, API responses, software versions, or primary agency documents) as of December 30, 2026.

*Snapshot reference:* NASA GCMD Keyword Management System (KMS) **Keyword Version 25.5** (scheme revision `2026-12-22T14:40:38.794Z`), fetched via `https://cmr.earthdata.nasa.gov/kms/`.

---

## 1. NASA GCMD Keyword & Infrastructure Defects (KMS v25.5)

| ID | Scheme | UUID / Endpoint | Defect Description | Evidence / Observed Value | Suggested Fix |
|:---|:---|:---|:---|:---|:---|
| GCMD-001 | `platforms` | `42c6ff80-849b-4ef5-b6ff-fd9416b8cf33` | **Severe taxonomic misclassification**: Finnish commercial LEO SAR constellation **ICEYE** is nested under `Sub_Category="Himawari"` (Japan's geostationary meteorological satellite series). | CSV row: `"Space-based Platforms","Earth Observation Satellites","Himawari","ICEYE","ICEYE","42c6ff80-849b-4ef5-b6ff-fd9416b8cf33"` | Reparent `ICEYE` to its own `Sub_Category` (or empty/commercial LEO SAR sub-category) separate from `Himawari`. |
| GCMD-002 | `platforms` | `0482af6d-f10e-4ec8-8967-382305909147` | **Non-ASCII punctuation in `Short_Name`**: `INSAT–3A` uses a Unicode en-dash (`U+2013`) instead of an ASCII hyphen-minus (`U+002D`), breaking exact string searches for `"INSAT-3A"`. | CSV row: `"INSAT–3A","Indian National Satellite - 3A"` | Replace `U+2013` with ASCII hyphen `-` (`INSAT-3A`). |
| GCMD-003 | `platforms` | `df92b83c-d6c1-4265-9f12-a69f9899d966` | **Leading whitespace and inconsistent casing in `Long_Name`**: `INSAT-3DS` has a leading space and lowercase `"second repeat"`. | CSV row: `"INSAT-3DS"," Indian National Satellite - 3D second repeat"` | Trim leading space and normalize casing (`"Indian National Satellite - 3D Second Repeat"` or official ISRO expansion). |
| GCMD-004 | `platforms` | `68ffbb98-51ec-4ab4-a402-72479b0885e4` | **Inverted `Short_Name` / `Long_Name` and missing hierarchy**: `FengYun-4` swaps short and long names, lacks a `Sub_Category`, and has no child spacecraft (`FY-4A`, `FY-4B`, `FY-4C`). | CSV row: `"Space-based Platforms","Earth Observation Satellites","","FengYun-4","FY-4","68ffbb98-51ec-4ab4-a402-72479b0885e4"` | Promote `FengYun-4` to `Sub_Category` (matching `FengYun-1`, `FengYun-2`, `FengYun-3`) and add child platforms `FY-4A`, `FY-4B`, `FY-4C` with `Short_Name="FY-4x"` and `Long_Name="FengYun-4x"`. |
| GCMD-005 | `platforms` | `87daf1d5-4f7c-40e9-8d31-4c816c320029` | **Misclassification of geostationary weather satellite**: `Kalpana-1` (`K1`, formerly MetSat-1, India's dedicated geostationary meteorological satellite) is placed under `Indian Remote Sensing Satellite (IRS)` (sun-synchronous land-imaging series). | CSV row: `"Space-based Platforms","Earth Observation Satellites","Indian Remote Sensing Satellite (IRS)","K1","Kalpana-1","87daf1d5-4f7c-40e9-8d31-4c816c320029"` | Move under an Indian geostationary meteorological satellite sub-category (or INSAT meteorological family) and document the former name `MetSat-1`. |
| GCMD-006 | `platforms` | `Elektro-L` & `FengYun-2` series | **Incomplete satellite fleets**: `Elektro-L` only includes `N1` and `N3` (missing launched `N2`, `N4`, and Feb 2026 `N5`); `FengYun-2` only includes `FY-2D` and `FY-2E` (missing `2A`, `2B`, `2C`, `2F`, `2G`, `2H`). | Verified in Stage 0a KMS v25.5 CSV grep; systematic scan to follow in Stage 0b. | Add all launched spacecraft with consistent naming and operational metadata. |
| GCMD-007 | Infrastructure (Viewer Redirect) | `https://gcmd.earthdata.nasa.gov/KeywordViewer/scheme/<scheme>/<uuid>` | **Path-stripping HTTP 301 redirect**: Legacy viewer deep links issue `301 Moved Permanently` with `Location: https://gkv-keyword.earthdatacloud.nasa.gov/`, dropping `/scheme/<scheme>/<uuid>` completely and breaking deep links to individual keywords. | Verified via `curl -sSI`: `HTTP/1.0 301` → `Location: https://gkv-keyword.earthdatacloud.nasa.gov/` | Preserve the request URI path in the CloudFront/redirect rule (`301` to `https://gkv-keyword.earthdatacloud.nasa.gov/scheme/<scheme>/<uuid>`). |
| GCMD-008 | Infrastructure (KMS API JSON/CSV) | `https://cmr.earthdata.nasa.gov/kms/concept/<uuid>?format=json` | **Stale viewer/header URLs emitted by KMS API**: API JSON payloads still return the broken legacy URL (`https://gcmd.earthdata.nasa.gov/KeywordViewer/scheme/...`) in the `"viewer"` field, and CSV headers still point to `https://gcmd.earthdata.nasa.gov/kms/...`. | Verified on Himawari-8 (`dd2591d9-35a1-4037-9664-bbfcf4c80b71`): `"viewer": "https://gcmd.earthdata.nasa.gov/KeywordViewer/scheme/platforms/dd2591d9-35a1-4037-9664-bbfcf4c80b71"`. | Update KMS serializers to emit `https://gkv-keyword.earthdatacloud.nasa.gov/scheme/...` and `https://cmr.earthdata.nasa.gov/kms/...`. |

*Note: A comprehensive automated audit across all downloaded KMS v25.5 schemes (`platforms`, `instruments`, `sciencekeywords`, `providers`, `ProjectionName`, `DataFormat`) will append additional verified findings in Stage 0b.*

---

## 2. Proposed New Keywords to Add to NASA GCMD

*To be populated and verified against `data/gcmd/index.json` starting in Stage 0b and expanded during each authoring stage.*

| Proposed Scheme | Proposed Hierarchy | Proposed Short_Name / Term | Proposed Long_Name | Rationale & Primary Reference |
|:---|:---|:---|:---|:---|

---

## 3. Wikipedia Entry Issues

*Populated continuously during chapter research and adversarial reviews.*

| ID | Article URL | Section | Issue / Discrepancy | Verified Primary-Source Correction | Stage Logged |
|:---|:---|:---|:---|:---|:---|

---

## 4. Primary & Agency Source Material Issues

*Populated continuously during chapter research and adversarial reviews.*

| ID | Source / URL | Issue (Erratum / Dead Link / Conflict) | Evidence / Resolution | Stage Logged |
|:---|:---|:---|:---|:---|

---

## 5. Software, Cloud Catalog & Dataset Issues

*Populated continuously during chapter research, code verification, and adversarial reviews.*

| ID | Tool / Dataset / Catalog | Version / Snapshot | Issue / Quirk / Deprecation | Workaround / Reference | Stage Logged |
|:---|:---|:---|:---|:---|:---|
