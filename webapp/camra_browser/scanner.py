"""Walk the processed-data tree and classify what is found.

Directory context supplies what the filename cannot: processing level, campaign
sub-period (WOEST ``iop``/``sop``/``other``), region tag, and whether a file is
a superseded copy.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Optional

from .config import (
    CAMPAIGNS, DATA_ROOT, LEVELS, SOURCES, SUPERSEDED_DIRS,
)
from .naming import _TS_RE, ParsedName, parse_filename

_DATE_DIR_RE = re.compile(r"^\d{8}$")
_QUICKLOOK_DIR_RE = re.compile(r"^quicklooks?(?:_v?\d+(?:\.\d+)*)?(?:_dark)?$", re.I)
_REGION_DIR_RE = re.compile(r"^(?:region_\d+|ccrest\d+)$", re.I)
_PERIOD_DIRS = {"iop", "sop", "other"}
_SCANTYPE_DIRS = {"ppi", "rhi", "vpt", "fix", "man", "srhi", "cal"}


@dataclass
class PathContext:
    """What the directory path tells us about a file."""

    campaign: str = ""
    level: str = ""
    period: str = ""        # iop / sop / other
    region: str = ""        # region_76, ccrest1
    stream: str = ""        # e.g. "ts" for ccrest-m time-series tree
    variant: str = ""       # e.g. woest-like-az-adjust
    date_dir: str = ""      # YYYYMMDD from the path, if present
    scantype_dir: str = ""  # ppi/rhi grouping dir inside quicklooks
    is_quicklook: bool = False
    quicklook_set: str = ""  # "quicklooks", "quicklooks_v2", "quicklooks_dark"
    superseded: bool = False


def classify_path(relative_parts: tuple) -> PathContext:
    """Classify the directory components of a path relative to a campaign dir."""
    ctx = PathContext()
    leftovers = []

    for part in relative_parts:
        lower = part.lower()

        if _QUICKLOOK_DIR_RE.match(part):
            ctx.is_quicklook = True
            ctx.quicklook_set = lower
            continue
        if lower in SUPERSEDED_DIRS:
            ctx.superseded = True
            continue
        if lower in LEVELS:
            ctx.level = lower
            continue
        if _DATE_DIR_RE.match(part):
            ctx.date_dir = part
            continue
        if lower in _PERIOD_DIRS:
            ctx.period = lower
            continue
        if _REGION_DIR_RE.match(part):
            ctx.region = lower
            continue
        if lower in _SCANTYPE_DIRS:
            ctx.scantype_dir = lower
            continue
        if lower == "ts":
            ctx.stream = "ts"
            continue
        leftovers.append(part)

    if leftovers:
        ctx.variant = "/".join(leftovers)
    return ctx


@dataclass
class FileRecord:
    """A single indexed file (data or quicklook)."""

    path: str
    campaign: str
    kind: str               # "data" or "quicklook"
    level: str              # product level, from the directory tree
    file_level: str         # level declared in the filename, where it differs
    period: str
    region: str
    stream: str
    variant: str
    date: str
    time: str
    datetime_iso: str
    scan_type: str
    scan_variant: str
    version: str
    angle_kind: str
    angle: Optional[float]
    qc_threshold: Optional[int]
    sweep: Optional[int]
    layout: str
    extras: str
    quicklook_set: str
    superseded: int
    size_bytes: int
    mtime: float
    #: Which configured holding this came from (see config.SOURCES). Set by
    #: scan_source; defaulted so the campaign walker can stay unchanged.
    source: str = "gws"


def _build_record(
    full_path: Path,
    campaign: str,
    ctx: PathContext,
    parsed: ParsedName,
    kind: str,
    stat_result: os.stat_result,
) -> FileRecord:
    date = parsed.date or ctx.date_dir
    # The directory tree is authoritative for product level: files under both
    # kasbex/L1 and kasbex/L1c are named "..._l1_...", so trusting the filename
    # would merge two distinct product sets.
    level = ctx.level or parsed.level
    scan_type = parsed.scan_type or ctx.scantype_dir

    return FileRecord(
        path=str(full_path),
        campaign=campaign,
        kind=kind,
        level=level,
        file_level=parsed.level,
        period=ctx.period,
        region=ctx.region,
        stream=ctx.stream,
        variant=ctx.variant,
        date=date,
        time=parsed.time,
        datetime_iso=parsed.datetime_iso,
        scan_type=scan_type,
        scan_variant=parsed.scan_variant,
        version=parsed.version,
        angle_kind=parsed.angle_kind,
        angle=parsed.angle,
        qc_threshold=parsed.qc_threshold,
        sweep=parsed.sweep,
        layout=parsed.layout,
        extras=",".join(parsed.extras),
        quicklook_set=ctx.quicklook_set,
        superseded=int(ctx.superseded),
        size_bytes=stat_result.st_size,
        mtime=stat_result.st_mtime,
    )


def scan_campaign(
    campaign: str, data_root: Path = DATA_ROOT
) -> Iterator[FileRecord]:
    """Yield a :class:`FileRecord` for every data and quicklook file found."""
    campaign_dir = data_root / campaign
    if not campaign_dir.is_dir():
        return

    for dirpath, dirnames, filenames in os.walk(campaign_dir, followlinks=False):
        dirnames.sort()
        rel = Path(dirpath).relative_to(campaign_dir).parts
        ctx = classify_path(rel)
        ctx.campaign = campaign

        for filename in sorted(filenames):
            lower = filename.lower()
            if lower.endswith((".nc", ".nc.gz")):
                kind = "data"
            elif lower.endswith((".png", ".jpg", ".jpeg")):
                kind = "quicklook"
            else:
                continue

            # Trailing-tilde emacs backups and hidden files are noise.
            if filename.startswith(".") or filename.endswith("~"):
                continue

            parsed = parse_filename(filename)
            if not parsed.ok:
                continue

            full_path = Path(dirpath) / filename
            try:
                stat_result = full_path.stat()
            except OSError:
                continue

            yield _build_record(full_path, campaign, ctx, parsed, kind, stat_result)


def scan_all(data_root: Path = DATA_ROOT) -> Iterator[FileRecord]:
    """Scan every configured campaign."""
    for campaign in CAMPAIGNS:
        yield from scan_campaign(campaign, data_root)


# --------------------------------------------------------------------------
# The CEDA archive layouts
#
# Neither archive tree is laid out like the working one, so each gets its own
# walker rather than another special case inside classify_path(). The
# *filenames* need no special handling: parse_filename already locates the
# timestamp and classifies the tokens around it, and that covers all three
# conventions, 1999 to now.
# --------------------------------------------------------------------------

#: /badc/ncas-cao/data/ncas-radar-camra-1/<YYYYMMDD>_<campaign>/...
_CEDA_DEPLOYMENT_RE = re.compile(r"^(?P<date>\d{8})_(?P<campaign>[a-z0-9-]+)$", re.I)

#: "level1" / "level0b", the archive's spelling of what the working tree
#: calls "L1" / "L0b".
_CEDA_LEVEL_RE = re.compile(r"^level[-_]?(?P<rest>[0-9][0-9a-z]*)$", re.I)

_YEAR_RE = re.compile(r"^(19|20)\d{2}$")
_TWO_DIGIT_RE = re.compile(r"^\d{2}$")
_VERSION_DIR_RE = re.compile(r"^v\d+(?:\.\d+)*$", re.I)


def _classify_ceda_cao(parts: tuple) -> PathContext:
    """Classify a path under the NCAS CAO archive root.

    ``<YYYYMMDD>_<campaign>/<version>/level1/<period>/<YYYY>/<MM>/<DD>/``,
    sometimes with the version directory repeated - the archive holds a
    ``v1.0.1/v1.0.1/`` as well as a ``v1.0.1/``, which is a packaging slip
    and duplicates every file beneath it.
    """
    ctx = PathContext()
    leftovers = []
    year = month = day = ""
    seen_version = ""

    for part in parts:
        lower = part.lower()
        deployment = _CEDA_DEPLOYMENT_RE.match(part)
        if deployment and not ctx.campaign:
            ctx.campaign = deployment.group("campaign").lower()
            continue
        level = _CEDA_LEVEL_RE.match(part)
        if level:
            ctx.level = "l" + level.group("rest").lower()
            continue
        if lower in _PERIOD_DIRS:
            ctx.period = lower
            continue
        if _VERSION_DIR_RE.match(part):
            if seen_version and seen_version == lower:
                # The duplicated version directory. Mark it superseded so it
                # is indexed but kept out of the default views, exactly as a
                # "prev" directory in the working tree would be.
                ctx.superseded = True
            seen_version = lower
            continue
        if _YEAR_RE.match(part) and not year:
            year = part
            continue
        if _TWO_DIGIT_RE.match(part):
            if not month:
                month = part
            elif not day:
                day = part
            continue
        leftovers.append(part)

    if year and month and day:
        ctx.date_dir = year + month + day
    if leftovers:
        ctx.variant = "/".join(leftovers)
    return ctx


#: What follows the timestamp in an old Chilbolton filename. Either a bare
#: scan type, or a scan number then the scan type then the acquisition mode:
#:
#:     ..._20130817081440_rhi.nc
#:     ..._20001207082013_650100101-ppi-dop.nc
#:     ..._20060301120000_679801701_rhi-ref.nc
#:     ..._20030303162011_6740-00101fix-dop.nc   (no separator at all)
#:
#: Searched for at the end rather than matched from the start, because the
#: scan number is written three different ways and sometimes runs straight
#: into the scan type.
_CHILBOLTON_SUFFIX_RE = re.compile(
    r"(?:^|[-_0-9])(?P<scan>rhi|ppi|fix|s-p)"
    r"(?:-(?P<mode>ref|dop))?$",
    re.I,
)


def _chilbolton_tokens(filename: str) -> tuple:
    """``(scan_type, mode)`` from an old Chilbolton filename.

    The general parser finds the timestamp but takes "650100101-ppi-dop"
    whole as the scan type, which is how the 2000-era files ended up filed
    under a scan type of "650100101".

    ``mode`` is carried as the stream, because ``ref`` and ``dop`` are two
    separate files recorded at the same instant - the reflectivity and
    Doppler halves of one scan - and the series key includes the stream, so
    this is what stops them being interleaved into a single sequence.
    """
    stem = filename.rsplit(".", 1)[0]
    match = _TS_RE.search(stem)
    if not match:
        return "", ""
    suffix = stem[match.end():].lstrip("-_")
    found = _CHILBOLTON_SUFFIX_RE.search(suffix)
    if not found:
        return "", ""
    return found.group("scan").lower(), (found.group("mode") or "").lower()


def _classify_ceda_chilbolton(parts: tuple) -> PathContext:
    """Classify a path under the old Chilbolton archive: ``<YYYY>/<MM>/<DD>``."""
    ctx = PathContext()
    digits = [p for p in parts if p.isdigit()]
    if len(digits) >= 3:
        ctx.date_dir = digits[0] + digits[1] + digits[2]
    # There is one product here and the files do not name a level; calling it
    # l1 keeps it alongside everything else in the level-aware views.
    ctx.level = "l1"
    return ctx


def scan_source(source: str) -> Iterator[FileRecord]:
    """Yield a :class:`FileRecord` for every file under one configured source."""
    spec = SOURCES.get(source)
    if spec is None:
        return
    layout = spec["layout"]
    if layout == "campaign":
        for campaign in CAMPAIGNS:
            for record in scan_campaign(campaign, Path(spec["root"])):
                record.source = source
                yield record
        return

    classify = (_classify_ceda_cao if layout == "ceda-cao"
                else _classify_ceda_chilbolton)
    #: The old archive is one continuous record rather than a set of
    #: campaigns, so it is filed under a campaign of its own.
    default_campaign = "" if layout == "ceda-cao" else "chilbolton-archive"

    root = Path(spec["root"])
    if not root.is_dir():
        return

    for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
        dirnames.sort()
        rel = Path(dirpath).relative_to(root).parts
        ctx = classify(rel)
        if not ctx.campaign:
            ctx.campaign = default_campaign
        if not ctx.campaign:
            continue            # above the per-deployment directories

        for filename in sorted(filenames):
            lower = filename.lower()
            if lower.endswith((".nc", ".nc.gz")):
                kind = "data"
            elif lower.endswith((".png", ".jpg", ".jpeg")):
                kind = "quicklook"
            else:
                continue
            if filename.startswith(".") or filename.endswith("~"):
                continue
            parsed = parse_filename(filename)
            if not parsed.ok:
                continue
            full_path = Path(dirpath) / filename
            try:
                stat_result = full_path.stat()
            except OSError:
                continue
            record = _build_record(
                full_path, ctx.campaign, ctx, parsed, kind, stat_result)
            record.source = source
            if layout == "ceda-chilbolton":
                scan_type, mode = _chilbolton_tokens(filename)
                if scan_type:
                    record.scan_type = scan_type
                record.stream = mode
            yield record
