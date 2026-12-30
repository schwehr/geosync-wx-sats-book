#!/usr/bin/env python3
"""Chapter 11: Cloud Platforms, Open Data Programs, and Scalable Access.

Offline-runnable utilities, URI/STAC builders, cloud-economics models, and
radiometric/fire-detection helpers matching Chapter 11 and
`code/gee/goes_abi_truecolor_fire.js`.

Zero live network calls and zero cloud credentials are required to import or
run this module. All CLI/SDK examples strictly use anonymous public access
(`--no-sign-request`, `botocore.UNSIGNED`) or `<YOUR_GCP_PROJECT>` placeholders.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import math
import re
from typing import Any

import numpy as np

# Verified NOAA GOES-R & Himawari S3 / GCS / Azure NODD bucket definitions (Dec 30, 2026)
GOES_SATELLITE_CONFIG: dict[int, dict[str, Any]] = {
    16: {
        "aws_bucket": "noaa-goes16",
        "gcs_bucket": "gcp-public-data-goes-16",
        "azure_container": "noaa-goes16",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewGOES16Object",
        "role_2026": "On-orbit storage (former GOES-East until Apr 7, 2025)",
        "longitude_deg_e": -75.2,
    },
    17: {
        "aws_bucket": "noaa-goes17",
        "gcs_bucket": "gcp-public-data-goes-17",
        "azure_container": "noaa-goes17",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewGOES17Object",
        "role_2026": "On-orbit storage (former GOES-West until Jan 4, 2023)",
        "longitude_deg_e": -104.7,
    },
    18: {
        "aws_bucket": "noaa-goes18",
        "gcs_bucket": "gcp-public-data-goes-18",
        "azure_container": "noaa-goes18",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewGOES18Object",
        "role_2026": "Operational GOES-West",
        "longitude_deg_e": -137.0,
    },
    19: {
        "aws_bucket": "noaa-goes19",
        "gcs_bucket": "gcp-public-data-goes-19",
        "azure_container": "noaa-goes19",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewGOES19Object",
        "role_2026": "Operational GOES-East (since Apr 7, 2025)",
        "longitude_deg_e": -75.2,
    },
}

HIMAWARI_SATELLITE_CONFIG: dict[int, dict[str, Any]] = {
    8: {
        "aws_bucket": "noaa-himawari8",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewHimawari8Object",
        "role_2026": "On-orbit backup (primary Jul 2015 - Dec 2022)",
        "longitude_deg_e": 140.7,
    },
    9: {
        "aws_bucket": "noaa-himawari9",
        "sns_arn": "arn:aws:sns:us-east-1:123901341784:NewHimawari9Object",
        "role_2026": "Operational JMA GEO imager (since Dec 13, 2022)",
        "longitude_deg_e": 140.7,
    },
}

# Standard GOES-R filename regex (PUG Volume 3 / NODD convention)
# Examples:
#   OR_ABI-L1b-RadF-M6C01_G19_s20260010000226_e20260010009534_c20260010009582.nc
#   OR_ABI-L2-MCMIPF-M6_G19_s20260010000226_e20260010009546_c20260010010005.nc
#   OR_GLM-L2-LCFA_G19_s20260010000000_e20260010000200_c20260010000218.nc
GOES_FILENAME_RE = re.compile(
    r"^(?P<env>[A-Z]{2})_"
    r"(?P<product>[A-Za-z0-9\-]+?)"
    r"(?:-M(?P<mode>\d)(?:C(?P<channel>\d{2}))?)?_"
    r"(?P<sat>G\d{2})_"
    r"s(?P<start>\d{14})_"
    r"e(?P<end>\d{14})_"
    r"c(?P<created>\d{14})"
    r"\.(?P<ext>[a-zA-Z0-9]+)$"
)


def _parse_goes_timestamp(ts14: str) -> datetime:
    """Parse 14-digit GOES timestamp YYYYJJJHHMMSSd (tenths of a second) to UTC datetime."""
    if len(ts14) != 14 or not ts14.isdigit():
        raise ValueError(f"Expected 14-digit GOES timestamp, got {ts14!r}")
    year = int(ts14[0:4])
    doy = int(ts14[4:7])
    hour = int(ts14[7:9])
    minute = int(ts14[9:11])
    second = int(ts14[11:13])
    tenths = int(ts14[13:14])
    base = datetime.strptime(f"{year:04d}{doy:03d}{hour:02d}{minute:02d}{second:02d}", "%Y%j%H%M%S")
    return base.replace(microsecond=tenths * 100_000, tzinfo=timezone.utc)


def parse_goes_abi_filename(filename: str) -> dict[str, Any]:
    """Parse a GOES-R NODD filename or S3 key into structured metadata.

    Parameters
    ----------
    filename : str
        Basename or full S3/GCS key of a GOES-R NetCDF-4 or FITS product.

    Returns
    -------
    dict
        Parsed environment, product short name, scan mode, channel (if single-band),
        spacecraft ID, UTC start/end/creation timestamps, scan duration, and extension.
    """
    basename = filename.rsplit("/", 1)[-1]
    match = GOES_FILENAME_RE.match(basename)
    if not match:
        raise ValueError(f"Filename does not match GOES-R naming grammar: {basename!r}")

    start_utc = _parse_goes_timestamp(match.group("start"))
    end_utc = _parse_goes_timestamp(match.group("end"))
    created_utc = _parse_goes_timestamp(match.group("created"))
    mode_str = match.group("mode")
    ch_str = match.group("channel")

    return {
        "filename": basename,
        "system_env": match.group("env"),
        "product": match.group("product"),
        "scan_mode": int(mode_str) if mode_str is not None else None,
        "channel": int(ch_str) if ch_str is not None else None,
        "spacecraft": match.group("sat"),
        "satellite_number": int(match.group("sat")[1:]),
        "start_utc": start_utc.isoformat().replace("+00:00", "Z"),
        "end_utc": end_utc.isoformat().replace("+00:00", "Z"),
        "created_utc": created_utc.isoformat().replace("+00:00", "Z"),
        "scan_duration_s": round((end_utc - start_utc).total_seconds(), 1),
        "processing_latency_s": round((created_utc - end_utc).total_seconds(), 1),
        "extension": match.group("ext"),
    }


def build_nodd_goes_prefix(
    satellite: int,
    product: str,
    dt_utc: datetime,
    gcp_project: str = "<YOUR_GCP_PROJECT>",
) -> dict[str, str]:
    """Construct verified AWS S3, GCS, and Azure Blob prefixes for NOAA NODD GOES-R data.

    Parameters
    ----------
    satellite : int
        GOES-R spacecraft number (16, 17, 18, or 19).
    product : str
        Top-level NODD product prefix, e.g. ``ABI-L1b-RadF``, ``ABI-L2-MCMIPF``,
        ``GLM-L2-LCFA``, or ``SUVI-L1b-Fe195``.
    dt_utc : datetime
        UTC timestamp locating the ``YYYY/JJJ/HH/`` partition.
    gcp_project : str
        Placeholder GCP project ID for Google Cloud SDK examples (no secrets).

    Returns
    -------
    dict[str, str]
        URIs, SNS topic ARN, and anonymous CLI commands across AWS, GCS, and Azure.
    """
    if satellite not in GOES_SATELLITE_CONFIG:
        raise ValueError(f"Unsupported GOES-R satellite {satellite}; expected one of {sorted(GOES_SATELLITE_CONFIG)}")
    cfg = GOES_SATELLITE_CONFIG[satellite]
    utc_dt = dt_utc.astimezone(timezone.utc) if dt_utc.tzinfo else dt_utc.replace(tzinfo=timezone.utc)
    prefix = f"{product.strip('/')}/{utc_dt:%Y}/{utc_dt:%j}/{utc_dt:%H}/"

    aws_uri = f"s3://{cfg['aws_bucket']}/{prefix}"
    gcs_uri = f"gs://{cfg['gcs_bucket']}/{prefix}"
    azure_url = f"https://goeseuwest.blob.core.windows.net/{cfg['azure_container']}/{prefix}"

    return {
        "satellite": f"GOES-{satellite}",
        "product": product.strip("/"),
        "prefix": prefix,
        "aws_s3_uri": aws_uri,
        "gcs_uri": gcs_uri,
        "azure_blob_prefix_url": azure_url,
        "aws_sns_topic_arn": cfg["sns_arn"],
        "aws_cli_command": f"aws s3 ls --no-sign-request {aws_uri}",
        "gcloud_cli_command": f"gcloud storage ls --project={gcp_project} {gcs_uri}",
        "boto3_unsigned_hint": "boto3.client('s3', region_name='us-east-1', config=Config(signature_version=UNSIGNED))",
    }


def build_himawari_s3_prefix(
    satellite: int,
    dt_utc: datetime,
    product_prefix: str = "AHI-L1b-FLDK",
) -> dict[str, str]:
    """Construct verified AWS NODD S3 prefix for JMA Himawari-8/9 AHI data.

    Himawari Full Disk (FLDK) observations partition keys by ``YYYY/MM/DD/HHMM/``
    rounded down to the 10-minute scan slot.
    """
    if satellite not in HIMAWARI_SATELLITE_CONFIG:
        raise ValueError(f"Unsupported Himawari satellite {satellite}; expected 8 or 9")
    cfg = HIMAWARI_SATELLITE_CONFIG[satellite]
    utc_dt = dt_utc.astimezone(timezone.utc) if dt_utc.tzinfo else dt_utc.replace(tzinfo=timezone.utc)
    slot_minute = (utc_dt.minute // 10) * 10
    prefix = f"{product_prefix.strip('/')}/{utc_dt:%Y}/{utc_dt:%m}/{utc_dt:%d}/{utc_dt:%H}{slot_minute:02d}/"
    aws_uri = f"s3://{cfg['aws_bucket']}/{prefix}"
    return {
        "satellite": f"Himawari-{satellite}",
        "prefix": prefix,
        "aws_s3_uri": aws_uri,
        "aws_sns_topic_arn": cfg["sns_arn"],
        "aws_cli_command": f"aws s3 ls --no-sign-request {aws_uri}",
    }


def compute_egress_vs_colocated_cost(
    volume_tb: float,
    months: int = 12,
    storage_usd_per_tb_month: float = 23.0,
    egress_usd_per_tb: float = 90.0,
    compute_usd_per_tb_processed: float = 1.5,
    n_external_users: int = 10,
) -> dict[str, float]:
    """Model cloud object-storage economics: download egress vs. co-located compute.

    Parameters
    ----------
    volume_tb : float
        Dataset volume in terabytes (TB, 10^12 B; or TiB consistently with pricing unit).
    months : int
        Retention duration in months.
    storage_usd_per_tb_month : float
        Standard cloud object storage rate (USD / TB / month; typical ~USD 21-23).
    egress_usd_per_tb : float
        Commercial internet data-transfer-out rate (USD / TB; typical ~USD 80-90).
    compute_usd_per_tb_processed : float
        In-region compute cost to scan and reduce 1 TB next to storage (USD / TB).
    n_external_users : int
        Number of independent external groups pulling a full copy under the
        download-first paradigm.

    Returns
    -------
    dict[str, float]
        Storage cost, traditional download-egress cost, co-located compute cost,
        savings ratio, and breakeven user count where egress exceeds annual storage.
    """
    if volume_tb <= 0 or months <= 0 or n_external_users < 1:
        raise ValueError("volume_tb, months, and n_external_users must be positive")

    storage_cost = volume_tb * months * storage_usd_per_tb_month
    total_egress_cost = n_external_users * volume_tb * egress_usd_per_tb
    download_model_total = storage_cost + total_egress_cost

    # In co-located compute, all N users run analysis in-region (zero internet egress
    # for raw data; negligible derived output assumed <= 0.1% of input volume).
    colocated_compute_cost = n_external_users * volume_tb * compute_usd_per_tb_processed
    derived_egress_cost = n_external_users * (0.001 * volume_tb) * egress_usd_per_tb
    colocated_total = storage_cost + colocated_compute_cost + derived_egress_cost

    # Under a sponsored open-data program (e.g., AWS NODD), user cost is compute only.
    sponsored_user_total = colocated_compute_cost + derived_egress_cost
    breakeven_users_vs_storage = storage_cost / (volume_tb * egress_usd_per_tb)

    return {
        "volume_tb": float(volume_tb),
        "months": float(months),
        "storage_cost_usd": round(storage_cost, 2),
        "download_egress_cost_usd": round(total_egress_cost, 2),
        "download_model_total_usd": round(download_model_total, 2),
        "colocated_compute_cost_usd": round(colocated_compute_cost, 2),
        "colocated_model_total_usd": round(colocated_total, 2),
        "sponsored_open_data_user_cost_usd": round(sponsored_user_total, 2),
        "download_to_colocated_ratio": round(download_model_total / colocated_total, 3),
        "breakeven_downloads_vs_storage": round(breakeven_users_vs_storage, 3),
    }


def estimate_http_range_amplification(
    file_size_mb: float,
    chunk_size_kb: float,
    subset_fraction: float,
    format_type: str = "netcdf4_classic",
    rtt_ms: float = 25.0,
) -> dict[str, float | int | str]:
    """Estimate HTTP GET/Range request overhead for archival vs. cloud-native formats.

    Parameters
    ----------
    file_size_mb : float
        Total size of one archival file or virtual store slice in megabytes (MB).
    chunk_size_kb : float
        Compressed chunk/tile size in kilobytes (KB).
    subset_fraction : float
        Fraction of the spatial/variable domain requested in ``(0, 1]``.
    format_type : str
        One of ``netcdf4_classic``, ``kerchunk``, ``zarr_v3_sharded``, or ``cog``.
    rtt_ms : float
        Single HTTP round-trip latency in milliseconds (ms).

    Returns
    -------
    dict
        Metadata requests, data chunk requests, sequential vs. parallel latency
        estimates (ms), and payload bytes transferred (MB).
    """
    if file_size_mb <= 0 or chunk_size_kb <= 0 or not (0.0 < subset_fraction <= 1.0):
        raise ValueError("Invalid size, chunk, or subset_fraction parameters")

    total_chunks = max(1, math.ceil((file_size_mb * 1024.0) / chunk_size_kb))
    data_chunks = max(1, math.ceil(total_chunks * subset_fraction))

    if format_type == "netcdf4_classic":
        # HDF5 superblock + root group + variable B-tree traversal (serial before chunk reads)
        meta_requests = 6
        serial_meta_rounds = 4
        data_requests = data_chunks
        concurrency = 4
    elif format_type == "kerchunk":
        # Pre-indexed JSON/Parquet reference table already maps exact byte offsets
        meta_requests = 1
        serial_meta_rounds = 1
        data_requests = data_chunks
        concurrency = 16
    elif format_type == "zarr_v3_sharded":
        # Single zarr.json + shard index tail read; coalesced contiguous byte ranges
        meta_requests = 2
        serial_meta_rounds = 2
        data_requests = max(1, math.ceil(data_chunks / 8))
        concurrency = 16
    elif format_type == "cog":
        # Single header IFD read (first 16-64 KB) + parallel tile range GETs
        meta_requests = 1
        serial_meta_rounds = 1
        data_requests = data_chunks
        concurrency = 16
    else:
        raise ValueError(f"Unknown format_type {format_type!r}")

    total_requests = meta_requests + data_requests
    data_rounds = math.ceil(data_requests / concurrency)
    est_latency_ms = (serial_meta_rounds + data_rounds) * rtt_ms
    payload_mb = round((data_chunks * chunk_size_kb) / 1024.0, 3)

    return {
        "format_type": format_type,
        "meta_requests": meta_requests,
        "data_requests": data_requests,
        "total_requests": total_requests,
        "estimated_latency_ms": round(est_latency_ms, 2),
        "payload_mb": payload_mb,
    }


def synthetic_green_reflectance(
    blue_c01: float | np.ndarray,
    red_c02: float | np.ndarray,
    nir_c03: float | np.ndarray,
    gamma: float = 2.2,
) -> dict[str, np.ndarray | float]:
    """Compute Bah et al. (2018) synthetic green band and gamma-corrected RGB for GOES ABI.

    Formula: ``G_syn = 0.45 * R + 0.10 * NIR + 0.45 * B`` (Bah, Gunshor, & Schmit,
    2018, *Earth and Space Science*, doi:10.1029/2018EA000379). Matches
    `code/gee/goes_abi_truecolor_fire.js`.
    """
    if gamma <= 0:
        raise ValueError("gamma must be positive")
    b = np.clip(np.asarray(blue_c01, dtype=np.float64), 0.0, 1.0)
    r = np.clip(np.asarray(red_c02, dtype=np.float64), 0.0, 1.0)
    nir = np.clip(np.asarray(nir_c03, dtype=np.float64), 0.0, 1.0)

    g_syn = np.clip(0.45 * r + 0.10 * nir + 0.45 * b, 0.0, 1.0)
    inv_gamma = 1.0 / gamma
    r_disp = np.power(r, inv_gamma)
    g_disp = np.power(g_syn, inv_gamma)
    b_disp = np.power(b, inv_gamma)

    is_scalar = np.ndim(b) == 0 and np.ndim(r) == 0 and np.ndim(nir) == 0
    if is_scalar:
        return {
            "green_linear": float(g_syn),
            "r_gamma": float(r_disp),
            "g_gamma": float(g_disp),
            "b_gamma": float(b_disp),
        }
    return {
        "green_linear": g_syn,
        "r_gamma": r_disp,
        "g_gamma": g_disp,
        "b_gamma": b_disp,
    }


def fire_hotspot_btd_detector(
    tb_39_k: float | np.ndarray,
    tb_103_k: float | np.ndarray,
    btd_threshold_k: float = 10.0,
    tb_39_min_k: float = 315.0,
) -> dict[str, Any]:
    """Detect sub-pixel thermal anomalies via GOES ABI 3.9 um - 10.3 um BTD.

    Mirrors the fire hotspot overlay logic in `code/gee/goes_abi_truecolor_fire.js`.
    """
    t39 = np.asarray(tb_39_k, dtype=np.float64)
    t103 = np.asarray(tb_103_k, dtype=np.float64)
    btd = t39 - t103
    is_fire = (btd >= btd_threshold_k) & (t39 >= tb_39_min_k)

    if np.ndim(btd) == 0:
        return {"btd_k": float(btd), "is_fire": bool(is_fire)}
    return {
        "btd_k": btd,
        "is_fire": is_fire,
        "fire_pixel_count": int(np.sum(is_fire)),
    }


def normalize_stac_bbox(bbox: list[float]) -> tuple[list[float], bool]:
    """Normalize a 2D STAC ``proj:bbox`` and flag inverted Y axes.

    Microsoft Planetary Computer's ``goes-cmi`` items generated by
    ``stactools-goes 0.1.8`` emit ``[xmin, ymax, xmax, ymin]`` (``ymin > ymax``).
    Returns ``(normalized_bbox, was_y_inverted)``.
    """
    if len(bbox) != 4:
        raise ValueError(f"Expected 4-element 2D bbox, got {len(bbox)} elements")
    x0, y0, x1, y1 = (float(v) for v in bbox)
    y_inverted = y0 > y1
    norm = [min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)]
    return norm, y_inverted


def build_mpc_stac_search_payload(
    satellite: str = "GOES-19",
    image_type: str = "FULL DISK",
    start_iso: str = "2026-06-01T00:00:00Z",
    end_iso: str = "2026-06-01T01:00:00Z",
    collection: str = "goes-cmi",
    limit: int = 10,
) -> dict[str, Any]:
    """Build an offline-validated STAC API ``/search`` POST body for Planetary Computer."""
    if collection not in {"goes-cmi", "goes-glm"}:
        raise ValueError(f"Unsupported MPC GEO collection: {collection!r}")
    query: dict[str, Any] = {"platform": {"eq": satellite}}
    if collection == "goes-cmi":
        if image_type not in {"FULL DISK", "CONUS", "MESOSCALE"}:
            raise ValueError(f"Invalid goes:image-type: {image_type!r}")
        query["goes:image-type"] = {"eq": image_type}
    return {
        "endpoint": "https://planetarycomputer.microsoft.com/api/stac/v1/search",
        "collections": [collection],
        "datetime": f"{start_iso}/{end_iso}",
        "query": query,
        "limit": int(limit),
    }


def get_cloud_platform_catalog() -> list[dict[str, Any]]:
    """Return structured 2026 catalog of major hyperscaler and agency GEO cloud portals.

    Covers all 7 operational geostationary meteorological fleets as of Dec 30, 2026.
    """
    return [
        {
            "platform": "AWS Open Data (NOAA NODD)",
            "operator": "Amazon Web Services / NOAA",
            "fleets": ["GOES", "Himawari", "Global Mosaic (GMGSI/GridSat-B1)"],
            "auth_model": "Anonymous (--no-sign-request / botocore.UNSIGNED)",
            "native_formats": ["NetCDF-4", "HSD (.DAT.bz2)", "FITS"],
            "api_protocol": "S3 REST + SNS/SQS event topics",
            "has_goes19": True,
        },
        {
            "platform": "Google Earth Engine (GEE)",
            "operator": "Google",
            "fleets": ["GOES", "Global CDR (GridSat-B1, lagged to Sep 2024)"],
            "auth_model": "Free non-commercial / commercial GCP project registration",
            "native_formats": ["Managed tiled ImageCollection"],
            "api_protocol": "GEE JS/Python functional DAG API + STAC JSON",
            "has_goes19": True,
        },
        {
            "platform": "Google Cloud Public Datasets (NODD)",
            "operator": "Google Cloud / NOAA",
            "fleets": ["GOES"],
            "auth_model": "Public GCS buckets (anonymous HTTP or <YOUR_GCP_PROJECT>)",
            "native_formats": ["NetCDF-4", "FITS"],
            "api_protocol": "GCS JSON/XML API + BigQuery metadata",
            "has_goes19": True,
        },
        {
            "platform": "Microsoft Planetary Computer (MPC)",
            "operator": "Microsoft Azure",
            "fleets": ["GOES"],
            "auth_model": "Anonymous STAC search + free short-lived SAS token signing",
            "native_formats": ["NetCDF-4 (no COG assets in goes-cmi)"],
            "api_protocol": "STAC API v1 + Azure Blob HTTPS",
            "has_goes19": True,
        },
        {
            "platform": "EUMETSAT Data Store / WEkEO / DestinE",
            "operator": "EUMETSAT / Copernicus / EU",
            "fleets": ["Meteosat (MFG/MSG/MTG)"],
            "auth_model": "Free user registration + OAuth2 (eumdac / HDA API)",
            "native_formats": ["NetCDF-4 (MTG FCI/IRS/LI)", "MSG Native (.nat)", "HRIT"],
            "api_protocol": "REST / OpenSearch / eumdac CLI / WEkEO HDA / DestinE Data Lake",
            "has_goes19": False,
        },
        {
            "platform": "JMA HimawariCloud / JAXA P-Tree / NICT",
            "operator": "JMA / JAXA / NICT",
            "fleets": ["Himawari"],
            "auth_model": "NMHS HTTP auth (HimawariCloud); free registration (JAXA P-Tree)",
            "native_formats": ["HSD (.DAT.bz2)", "NetCDF-4 (JAXA P-Tree)"],
            "api_protocol": "HTTPS / FTP / SFTP (plus AWS noaa-himawari8/9 mirror)",
            "has_goes19": False,
        },
        {
            "platform": "CMA FENGYUN Satellite Data Center",
            "operator": "CMA / NSMC",
            "fleets": ["Fengyun (FY-2, FY-4A/4B/4C)"],
            "auth_model": "Free registration (approval for bulk/NRT feeds)",
            "native_formats": ["HDF5", "NetCDF-4"],
            "api_protocol": "Web order portal + FTP/HTTP pull",
            "has_goes19": False,
        },
        {
            "platform": "ISRO MOSDAC",
            "operator": "ISRO / Space Applications Centre",
            "fleets": ["INSAT (INSAT-3D/3DR/3DS, Kalpana-1)"],
            "auth_model": "Free registration (SFTP / mdapi tokens)",
            "native_formats": ["HDF5", "GeoTIFF"],
            "api_protocol": "HTTPS portal + SFTP + REST API",
            "has_goes19": False,
        },
        {
            "platform": "KMA NMSC API Hub",
            "operator": "Korea Meteorological Administration",
            "fleets": ["Cheollian (COMS-1, GK-2A; GK-2B via KIOST)"],
            "auth_model": "Free registration + API key",
            "native_formats": ["NetCDF-4", "HRIT"],
            "api_protocol": "HTTPS REST API + web archive",
            "has_goes19": False,
        },
        {
            "platform": "Roshydromet SRC Planeta",
            "operator": "Roshydromet / Roscosmos",
            "fleets": ["Elektro-L (Nos. 2-5)", "Arktika-M (HEO)"],
            "auth_model": "Institutional / WMO GTS exchange (restricted web portal)",
            "native_formats": ["HRIT", "NetCDF", "HDF5"],
            "api_protocol": "Direct broadcast + institutional FTP/GTS",
            "has_goes19": False,
        },
    ]


def main() -> int:
    """Run offline self-checks demonstrating all Chapter 11 utilities."""
    sample_key = (
        "ABI-L1b-RadF/2026/001/00/"
        "OR_ABI-L1b-RadF-M6C01_G19_s20260010000226_e20260010009534_c20260010009582.nc"
    )
    parsed = parse_goes_abi_filename(sample_key)
    nodd = build_nodd_goes_prefix(19, "ABI-L2-MCMIPF", datetime(2026, 1, 1, 0, 0, tzinfo=timezone.utc))
    hima = build_himawari_s3_prefix(9, datetime(2026, 1, 1, 0, 17, tzinfo=timezone.utc))
    econ = compute_egress_vs_colocated_cost(volume_tb=100.0, months=12, n_external_users=10)
    rng_nc = estimate_http_range_amplification(266.0, 256.0, 0.05, "netcdf4_classic")
    rng_kc = estimate_http_range_amplification(266.0, 256.0, 0.05, "kerchunk")
    rgb = synthetic_green_reflectance(0.18, 0.14, 0.42)
    fire = fire_hotspot_btd_detector(345.0, 298.0)
    bbox_norm, inverted = normalize_stac_bbox(
        [-5433892.69, 5433892.69, 5433893.21, -5433893.21]
    )
    stac_payload = build_mpc_stac_search_payload()
    catalog = get_cloud_platform_catalog()

    summary = {
        "parsed_goes19_key": parsed,
        "nodd_goes19_prefix": nodd["aws_s3_uri"],
        "himawari9_prefix": hima["aws_s3_uri"],
        "egress_vs_colocated_ratio": econ["download_to_colocated_ratio"],
        "range_latency_ms": {"netcdf4_classic": rng_nc["estimated_latency_ms"], "kerchunk": rng_kc["estimated_latency_ms"]},
        "synthetic_green_linear": round(float(rgb["green_linear"]), 4),
        "fire_detection_example": fire,
        "mpc_bbox_normalized": {"bbox": bbox_norm, "was_y_inverted": inverted},
        "mpc_search_collection": stac_payload["collections"][0],
        "catalog_platform_count": len(catalog),
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
