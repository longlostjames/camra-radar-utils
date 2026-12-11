"""Parsing of CAMRa data and quicklook filenames.

The processed tree has accumulated several filename conventions over the years.
Rather than enumerate them, the parser locates the timestamp and then classifies
the remaining underscore-separated tokens by shape.  Conventions handled:

Data files::

    ncas-radar-camra-1_cao_20250731-092517_ppi_l1_v1.0.0.nc
    ncas-radar-camra-1_cao_20240228-102329_fix-ts_l0b_v1.0.nc
    ncas-radar-camra-1_cao_20240202-120000_rhi-ccrest1_l1_v1.0.0.nc
    radar-camra_20230612120854_rhi-raw_rhi.nc                      (legacy)

Quicklook images::

    ncas-radar-camra-1_cao_20250731-153932_rhi_az315.00_qc7_2x2_l1_v1.0.1.png
    ncas-radar-camra-1_cao_20250731-092517_ppi_el1.00_qc7_map_l1_v1.0.1.png
    ncas-radar-camra-1_chilbolton_20120403-120000_rhi_az315.00_l1_v1.0.0.png
    ncas-radar-camra-1_cao_20230613-074726_ppi_l1_v1.0.0_sweep-0.png
"""

from __future__ import annotations

import datetime as _dt
import re
from dataclasses import dataclass, field
from typing import Optional

from .config import LEVELS

# 20250731-092517  or  20250731_092517  or  20230612120854 (legacy, contiguous)
_TS_RE = re.compile(r"(?P<date>\d{8})[-_]?(?P<time>\d{6})(?!\d)")

_ANGLE_RE = re.compile(r"^(?P<kind>az|el)(?P<value>-?\d+(?:\.\d+)?)$", re.I)
_QC_RE = re.compile(r"^qc(?P<value>\d+)$", re.I)
_SWEEP_RE = re.compile(r"^sweep-(?P<value>\d+)$", re.I)
_VERSION_RE = re.compile(r"^v?(?P<value>\d+\.\d+(?:\.\d+)?)$", re.I)
_LAYOUT_RE = re.compile(r"^\d+x\d+$")


@dataclass
class ParsedName:
    """Structured form of a CAMRa data or quicklook filename."""

    filename: str
    ok: bool = False
    prefix: str = ""           # e.g. "ncas-radar-camra-1_cao"
    date: str = ""             # YYYYMMDD
    time: str = ""             # HHMMSS
    timestamp: Optional[_dt.datetime] = None
    scan_type: str = ""        # ppi, rhi, vpt, fix, man, srhi ...
    scan_variant: str = ""     # the "-ts" of "fix-ts", "ccrest1" of "rhi-ccrest1"
    level: str = ""            # l1, l1c, l0b ...
    version: str = ""          # 1.0.1
    angle_kind: str = ""       # "az" or "el"
    angle: Optional[float] = None
    qc_threshold: Optional[int] = None
    sweep: Optional[int] = None
    layout: str = ""           # "2x2", "4x1"
    extras: list = field(default_factory=list)  # map, dbz, raw ...

    @property
    def datetime_iso(self) -> str:
        return self.timestamp.isoformat() if self.timestamp else ""


def parse_filename(filename: str) -> ParsedName:
    """Parse a CAMRa data or quicklook filename.

    Returns a :class:`ParsedName` with ``ok=False`` if no timestamp could be
    located, in which case the caller should fall back to directory context.
    """
    parsed = ParsedName(filename=filename)

    stem = filename
    for suffix in (".nc", ".png", ".jpg", ".jpeg", ".csv", ".gz"):
        if stem.lower().endswith(suffix):
            stem = stem[: -len(suffix)]
    # handle double extensions such as .nc.gz
    if stem.lower().endswith(".nc"):
        stem = stem[:-3]

    match = _TS_RE.search(stem)
    if not match:
        return parsed

    parsed.ok = True
    parsed.date = match.group("date")
    parsed.time = match.group("time")
    try:
        parsed.timestamp = _dt.datetime.strptime(
            parsed.date + parsed.time, "%Y%m%d%H%M%S"
        )
    except ValueError:
        # e.g. an impossible date in a hand-renamed file
        parsed.ok = False
        return parsed

    parsed.prefix = stem[: match.start()].strip("_-")
    tail = stem[match.end():].strip("_")
    if not tail:
        return parsed

    tokens = [t for t in tail.split("_") if t]

    # The first token is the scan type, possibly with a hyphenated variant.
    first = tokens[0]
    if "-" in first and not _SWEEP_RE.match(first):
        parsed.scan_type, _, parsed.scan_variant = first.partition("-")
    else:
        parsed.scan_type = first
    parsed.scan_type = parsed.scan_type.lower()

    for token in tokens[1:]:
        angle_match = _ANGLE_RE.match(token)
        if angle_match:
            parsed.angle_kind = angle_match.group("kind").lower()
            try:
                parsed.angle = float(angle_match.group("value"))
            except ValueError:
                pass
            continue

        qc_match = _QC_RE.match(token)
        if qc_match:
            parsed.qc_threshold = int(qc_match.group("value"))
            continue

        sweep_match = _SWEEP_RE.match(token)
        if sweep_match:
            parsed.sweep = int(sweep_match.group("value"))
            continue

        if token.lower() in LEVELS:
            parsed.level = token.lower()
            continue

        if _LAYOUT_RE.match(token):
            parsed.layout = token
            continue

        version_match = _VERSION_RE.match(token)
        if version_match:
            parsed.version = version_match.group("value")
            continue

        parsed.extras.append(token.lower())

    return parsed


def scan_type_label(scan_type: str) -> str:
    """Human-readable label for a scan type code."""
    from .config import SCAN_TYPE_LABELS

    return SCAN_TYPE_LABELS.get(scan_type.lower(), scan_type.upper() or "unknown")


def format_date(datestr: str) -> str:
    """``20250731`` -> ``2025-07-31``."""
    if len(datestr) == 8 and datestr.isdigit():
        return f"{datestr[:4]}-{datestr[4:6]}-{datestr[6:]}"
    return datestr


def format_time(timestr: str) -> str:
    """``092517`` -> ``09:25:17``."""
    if len(timestr) == 6 and timestr.isdigit():
        return f"{timestr[:2]}:{timestr[2:4]}:{timestr[4:]}"
    return timestr
