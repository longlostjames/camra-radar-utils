"""On-the-fly rendering of CAMRa sweeps with Py-ART.

Colour maps and limits follow the house style used by the ``make_*_quicklooks.py``
scripts so that rendered figures are comparable with the stored quicklooks.

Rendered PNGs are cached on disk, keyed by the request parameters and the source
file's mtime, so repeat views are served without re-reading the NetCDF.
"""

from __future__ import annotations

import contextlib
import copy
import datetime
import gc
import hashlib
import io
import json
import math
import os
import sys
import threading
import time
import warnings
from functools import lru_cache
from pathlib import Path
from typing import Optional, Sequence

import matplotlib

matplotlib.use("Agg")  # noqa: E402  - must precede any pyplot import

import matplotlib.style  # noqa: E402 - not exposed via the matplotlib package
import numpy as np  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.ticker import FuncFormatter, MaxNLocator  # noqa: E402

from .config import (  # noqa: E402
    DEFAULT_FIELDS,
    DEFAULT_QC_THRESHOLD,
    FIELD_STYLES,
    MAP_DOWNLOAD,
    MAP_DOWNLOAD_TIMEOUT,
    RENDER_CACHE,
    RENDER_MEMORY_BUDGET,
)

warnings.filterwarnings("ignore", category=UserWarning)

# cmweather registers HomeyerRainbow / SpectralExtended / balance with matplotlib.
try:  # pragma: no cover - import side effect only
    import cmweather  # noqa: F401
    _HAVE_CMWEATHER = True
except ImportError:  # pragma: no cover
    _HAVE_CMWEATHER = False

_FALLBACK_CMAPS = {
    "HomeyerRainbow": "turbo",
    "SpectralExtended": "Spectral_r",
    "balance": "RdBu_r",
}


class RenderError(RuntimeError):
    """Raised when a sweep cannot be rendered."""


#: Ratio of peak render memory to on-disk bytes for one field. Measured at
#: ~4.8x on top of a naive float64 estimate; see _check_memory_budget.
_EXPANSION_FACTOR = 20.0

#: Rendering is serialised. Two reasons: matplotlib figures must not be driven
#: from several threads at once, and concurrent renders of large files would
#: multiply the memory estimate in _check_memory_budget. The time slider
#: prefetches several frames at a time, so this path really is hit
#: concurrently. For genuine parallelism run multiple worker *processes*
#: (see the deployment notes in the README).
_RENDER_LOCK = threading.Lock()

#: Every read of a NetCDF file goes through this, and it is not optional:
#: the HDF5 library underneath netCDF4 is, in the ordinary conda build, not
#: compiled thread-safe, and the dev server is threaded. Two threads reading
#: two different files at once is enough to segfault the process outright -
#: reproduced in about 25 seconds with three header readers against one
#: Py-ART reader. Nothing is logged when it happens; the process is simply
#: gone, which makes it a miserable thing to diagnose after the fact.
#:
#: Held only around the file access, never around drawing, so a page asking
#: for a sweep list does not wait on somebody else's figure. It is a
#: *different* lock from _RENDER_LOCK for that reason. Nothing may take
#: _RENDER_LOCK while holding this one.
_NETCDF_LOCK = threading.RLock()

#: Bumped whenever _draw changes how a figure looks or where its panels sit.
#: It is part of the cache key, so old frames are not served by new code --
#: which otherwise silently hides renderer changes behind the cache, and in
#: the case of the panel geometry would hand the browser a pixel mapping for
#: a figure it is no longer looking at.
_RENDERER_REVISION = 27

#: How a figure may be drawn.
#:
#: ``scan``         the scan's own geometry: PPI, RHI or time-height VPT
#: ``trange``       time against range, for the rays of the selected sweep
#: ``trange-file``  the same, for every ray in the file
#:
#: The time-range views plot the rays as they were collected rather than
#: where they pointed, which is what shows a cell developing over a staring
#: record, or the gate-by-gate behaviour of a scan whose geometry is
#: irrelevant to the question being asked.
#: ``ray`` plots one ray's gates as a line against range, one stacked panel
#: per field, rather than drawing the sweep as a picture. The ray is the one
#: nearest a point clicked in the scan view.
VIEWS = ("scan", "trange", "trange-file", "ray")

#: The subset of :data:`VIEWS` drawn as time against range.
TIME_RANGE_VIEWS = ("trange", "trange-file")

#: Effective earth radius, in metres: the 4/3 model Py-ART's
#: ``antenna_to_cartesian`` uses to place a gate, and so the one that has to
#: be used to find a gate's ray again.
_EFFECTIVE_EARTH_RADIUS_M = 6371000.0 * 4.0 / 3.0


def _normalise_view(view: str, sweep: int, basemap: str) -> tuple:
    """Fold options that this view ignores onto their defaults.

    Two of them have no effect in a time-range view: a base map, because the
    axes are not a map, and -- for the whole-file view -- which sweep is
    selected, because every ray is drawn whatever it says. Folding them here
    rather than leaving them in the caller's hands keeps one figure to one
    cache entry: otherwise stepping the sweep slider in the whole-file view
    would re-render and re-store the identical image once per sweep.

    Returns ``(view, sweep, basemap)``, with an unrecognised view treated as
    ``"scan"``.
    """
    if view not in VIEWS:
        view = "scan"
    if view in TIME_RANGE_VIEWS:
        basemap = "off"
        if view == "trange-file":
            sweep = 0
    elif view == "ray":
        # Same reasoning: a line plot against range is not a map either, so
        # a base map left on would cost a cache entry per coastline setting
        # without changing a pixel.
        basemap = "off"
    return view, sweep, basemap


def _resolve_cmap(name: str) -> str:
    if _HAVE_CMWEATHER:
        return name
    return _FALLBACK_CMAPS.get(name, name)


def _cache_key(**params) -> str:
    blob = "|".join(f"{k}={params[k]}" for k in sorted(params))
    return hashlib.sha256(blob.encode()).hexdigest()[:32]


def _cache_path(key: str) -> Path:
    cache_dir = Path(RENDER_CACHE)
    # Shard by first two characters to keep directory sizes sane.
    shard = cache_dir / key[:2]
    shard.mkdir(parents=True, exist_ok=True)
    return shard / f"{key}.png"


def clear_cache() -> int:
    """Delete every cached render. Returns the number of files removed."""
    cache_dir = Path(RENDER_CACHE)
    if not cache_dir.is_dir():
        return 0
    removed = 0
    for path in cache_dir.rglob("*.png"):
        try:
            path.unlink()
            removed += 1
        except OSError:
            pass
    # The settled layouts go with them. They are not figures, so they are
    # not counted, but leaving them would mean a re-render reproduced the
    # layout of the figures just discarded - which is the opposite of what
    # someone clearing the cache is asking for.
    for path in (cache_dir / "_layouts").glob("*.json"):
        try:
            path.unlink()
        except OSError:
            pass
    with _LAYOUT_CACHE_LOCK:
        _LAYOUT_CACHE.clear()
    return removed


def _read_radar(path: str, include: Optional[Sequence[str]] = None):
    """Read a file with Py-ART, loading only the fields asked for.

    Some files in the tree are several hundred megabytes. Reading every field
    from one of those exhausts memory and the process is killed, so always
    restrict the read to the fields actually needed.
    """
    import pyart

    kwargs = {}
    if include:
        kwargs["include_fields"] = list(include)
    with _NETCDF_LOCK:
        try:
            return pyart.io.read_cfradial(path, **kwargs)
        except Exception:  # noqa: BLE001 - fall back to the generic reader
            try:
                return pyart.io.read(path)
            except Exception:  # noqa: BLE001
                pass
            # Last resort: the pre-CfRadial Chilbolton files, which neither
            # Py-ART reader can open.
            try:
                return _read_chilbolton_cf(path, include)
            except RenderError:
                raise
            except Exception as exc:  # noqa: BLE001
                raise RenderError(
                    f"could not read {Path(path).name}: {exc}"
                ) from exc


#: Field names in the old Chilbolton files that mean the same thing as a
#: differently-named field in the modern ones. Mapping them means one set of
#: colour maps and limits (FIELD_STYLES) covers both archives, and that the
#: field checkboxes keep their familiar names across a source switch.
#:
#: The archive has two conventions, not one. Up to 2005 a scan was written as
#: a pair of files - ``-ref`` holding Zh/Zdr/Ldr and ``-dop`` holding the
#: Doppler and phase fields - with lower-case names; from 2005 it is one file
#: per scan using the upper-case names the modern tree still uses. The
#: lower-case names are read from the variables' own long_names:
#: ``v1``/``v2`` are "Doppler velocity (H)" and "(H&V)", and the plain ``v``
#: of the earlier files is the H&V one.
CHILBOLTON_FIELD_ALIASES = {
    # 2005-2013, single file per scan
    "ZED_H": "DBZ_H",
    "PDP": "PHIDP",
    # 2000-2005, -ref / -dop pairs
    "Zh": "DBZ_H",
    "Zdr": "ZDR",
    "Ldr": "LDR",
    "phi_dp": "PHIDP",
    "v": "VEL_HV",
    "v1": "VEL_H",
    "v2": "VEL_HV",
    "v_unfolded": "VEL_UHV",
}

#: Coordinate variables whose name changed between the two eras. The older
#: files use ``azim``/``elev`` and store the radar's own altitude in
#: ``altitude``; the newer ones use the full words and ``height``.
CHILBOLTON_COORD_ALIASES = {
    "azimuth": ("azimuth", "azim"),
    "elevation": ("elevation", "elev"),
    "altitude": ("height", "altitude"),
}


def _is_chilbolton_cf(ds) -> bool:
    """True for the old CF-1.0 archive format, false for CfRadial.

    CfRadial always carries ``sweep_mode``; the 1999-2013 Chilbolton files
    have no sweep variables at all and declare plain ``CF-1.0``. That makes
    the two unambiguous to tell apart from the header.
    """
    if "sweep_mode" in ds.variables:
        return False
    conventions = str(getattr(ds, "Conventions", "") or "")
    return "cfradial" not in conventions.lower()


def _read_chilbolton_cf(path: str, include: Optional[Sequence[str]] = None):
    """Build a Py-ART radar from a pre-CfRadial Chilbolton CAMRa file.

    The 1999-2013 archive under ``/badc/chilbolton`` is CF-1.0, not
    CfRadial: one sweep per file, no ``sweep``/``sweep_mode``/``fixed_angle``
    variables, and the radar's own altitude stored as ``height`` rather than
    ``altitude`` - which is the single missing name that makes Py-ART's own
    readers fail with ``KeyError: 'altitude'``.

    Everything else a Radar needs is present, so rather than patch Py-ART we
    assemble the object here. Callers must hold ``_NETCDF_LOCK``.
    """
    import netCDF4
    import pyart

    with netCDF4.Dataset(path) as ds:
        variables = ds.variables

        def pick(role):
            """The variable filling a role, under whichever name this era uses."""
            for name in CHILBOLTON_COORD_ALIASES.get(role, (role,)):
                if name in variables:
                    return variables[name]
            return None

        for role in ("time", "range", "azimuth", "elevation"):
            if pick(role) is None:
                names = "/".join(CHILBOLTON_COORD_ALIASES.get(role, (role,)))
                raise RenderError(
                    f"{Path(path).name} is missing '{names}'; "
                    f"not a Chilbolton CAMRa file"
                )

        # These files count decimal *hours* from midnight, where CfRadial
        # counts seconds. Py-ART's own title helper does int(time[0]) before
        # converting, which throws away everything below one unit - a
        # harmless sub-second rounding on a CfRadial file, but up to 59
        # minutes here, so an 08:20 scan was captioned 08:00. Normalising to
        # seconds on the way in fixes that everywhere at once.
        time_var = variables["time"]
        time_data = np.ma.filled(time_var[:], 0.0).astype("float64")
        time_units = str(getattr(time_var, "units", "seconds since 1970-01-01"))
        scale = {"hour": 3600.0, "hours": 3600.0, "minute": 60.0,
                 "minutes": 60.0, "day": 86400.0, "days": 86400.0}
        head, _, rest = time_units.partition(" since ")
        factor = scale.get(head.strip().lower())
        if factor and rest:
            time_data = time_data * factor
            time_units = f"seconds since {rest}"
        time = dict(
            data=time_data, units=time_units,
            standard_name="time", long_name="time",
            calendar=getattr(time_var, "calendar", "gregorian"),
        )
        # Range is in kilometres in the pre-2005 files and metres after, and
        # Py-ART takes it as metres either way. Without the conversion the
        # older half of the archive plots a 90 km scan as 90 m of range.
        range_var = variables["range"]
        range_data = np.ma.filled(range_var[:], 0.0).astype("float64")
        if str(getattr(range_var, "units", "")).strip().lower() in ("km", "kilometers",
                                                                    "kilometres"):
            range_data = range_data * 1000.0
        _range = dict(
            data=range_data,
            units="meters", standard_name="projection_range_coordinate",
            long_name="range_to_measurement_volume",
            meters_to_center_of_first_gate=0.0, spacing_is_constant="true",
        )
        azimuth = dict(data=np.ma.filled(pick("azimuth")[:], 0.0)
                       .astype("float64"), units="degrees")
        elevation = dict(data=np.ma.filled(pick("elevation")[:], 0.0)
                         .astype("float64"), units="degrees")

        def scalar(name, default):
            var = pick(name) if name in CHILBOLTON_COORD_ALIASES else \
                variables.get(name)
            if var is None:
                return float(default)
            return float(np.ma.filled(np.ma.asarray(var[:]),
                                      default).ravel()[0])

        # Longitude is stored as 0-360 (358.563 for Chilbolton); Py-ART and
        # the map projections want -180..180.
        lon = scalar("longitude", -1.4385)
        latitude = dict(data=np.array([scalar("latitude", 51.1445)]),
                        units="degrees_north")
        longitude = dict(data=np.array([lon - 360.0 if lon > 180.0 else lon]),
                         units="degrees_east")
        # The radar's own altitude, not gate heights: "height" in the newer
        # files, "altitude" in the older ones.
        altitude = dict(data=np.array([scalar("altitude", 84.0)]),
                        units="meters")

        n_rays = len(azimuth["data"])
        declared = str(getattr(ds, "scantype", "") or "").lower()
        is_rhi = "rhi" in declared
        sweep_mode_text = "rhi" if is_rhi else "azimuth_surveillance"
        fixed = scalar("scan_angle", azimuth["data"][0] if is_rhi
                       else elevation["data"][0])

        sweep_number = dict(data=np.array([0], dtype="int32"))
        sweep_mode = dict(data=np.array([sweep_mode_text], dtype="S32"))
        fixed_angle = dict(data=np.array([fixed], dtype="float64"))
        sweep_start_ray_index = dict(data=np.array([0], dtype="int32"))
        sweep_end_ray_index = dict(data=np.array([n_rays - 1], dtype="int32"))

        wanted = set(include) if include else None
        fields = {}
        for name, var in variables.items():
            if var.ndim != 2 or var.dimensions[:2] != ("time", "range"):
                continue
            target = CHILBOLTON_FIELD_ALIASES.get(name, name)
            if wanted is not None and target not in wanted and name not in wanted:
                continue
            data = np.ma.masked_invalid(np.ma.asarray(var[:]).astype("float64"))
            fill = getattr(var, "missing_value", getattr(var, "_FillValue", None))
            if fill is not None:
                data = np.ma.masked_values(data, float(fill))
            fields[target] = {
                "data": data,
                "units": getattr(var, "units", ""),
                "long_name": getattr(var, "long_name", target),
                "standard_name": getattr(var, "chilbolton_standard_name", target),
                "_FillValue": -9999.0,
            }

        if not fields:
            raise RenderError(
                f"none of the requested fields are in {Path(path).name}"
            )

        metadata = {
            "instrument_name": "ncas-radar-camra-1",
            "title": str(getattr(ds, "title", "") or ""),
            "source": str(getattr(ds, "source", "") or ""),
            "original_container": "chilbolton-cf",
        }

    return pyart.core.Radar(
        time, _range, fields, metadata,
        "rhi" if is_rhi else "ppi",
        latitude, longitude, altitude,
        sweep_number, sweep_mode, fixed_angle,
        sweep_start_ray_index, sweep_end_ray_index,
        azimuth, elevation,
    )


#: What the whole-file time-range view costs over drawing a single sweep.
#: The mesh coordinates are built for every ray in the record rather than
#: for one sweep's worth, so the cost scales with the file rather than with
#: a twentieth of it. Measured on a 203 MB, 20-sweep CCREST-M volume, peak
#: RSS in a fresh process:
#:
#:     one field    0.69 GB scan     1.79 GB whole file
#:     two fields   0.96 GB scan     3.12 GB whole file
#:
#: so each extra field costs about 1.33 GB in this view against 0.27 GB in
#: a scan view -- a ratio of just under five, which is what this is. Like
#: _EXPANSION_FACTOR it is a straight-line estimate with no term for the
#: fixed cost of reading the file, so it is approximate; what it has to get
#: right is refusing the renders that would otherwise take the process from
#: comfortable to killed, and on this file it draws that line between two
#: fields and four.
_WHOLE_FILE_MEMORY_FACTOR = 5.0


def _memory_multiplier(view: str) -> float:
    """How much more than a single-sweep render this view is expected to cost."""
    return _WHOLE_FILE_MEMORY_FACTOR if view == "trange-file" else 1.0


def _check_memory_budget(path: str, wanted: Sequence[str],
                         multiplier: float = 1.0) -> None:
    """Refuse renders whose estimated memory cost is unreasonable.

    Py-ART expands each stored field to a float64 masked array, and matplotlib
    holds further copies while drawing, so peak memory is far above the on-disk
    size. The factor below was calibrated against a 446 MB / 16-field CCREST-M
    file, where a four-field render peaked at about 2.0 GB. Failing here with a
    clear message is much better than being killed by the OOM reaper
    mid-request.

    ``multiplier`` charges a view that costs more than that calibration
    assumed; see :func:`_memory_multiplier`.
    """
    import netCDF4

    try:
        size = os.path.getsize(path)
        if size < 64 * 1024**2:        # small files are never a problem
            return
        with _NETCDF_LOCK, netCDF4.Dataset(path) as ds:
            n_fields = sum(1 for v in ds.variables.values() if v.ndim >= 2)
            present = [name for name in wanted if name in ds.variables]
    except OSError:
        return

    if not n_fields or not present:
        return

    per_field = (size / n_fields) * _EXPANSION_FACTOR * max(multiplier, 1.0)
    estimate = per_field * len(present)
    if estimate > RENDER_MEMORY_BUDGET:
        affordable = max(1, int(RENDER_MEMORY_BUDGET / per_field))
        raise RenderError(
            f"This file is {size / 1024**3:.1f} GB across {n_fields} fields. "
            f"Rendering {len(present)} of them needs about "
            f"{estimate / 1024**3:.1f} GB, over the "
            f"{RENDER_MEMORY_BUDGET / 1024**3:.1f} GB budget.\n"
            f"Select about {affordable} field(s) at a time, or raise "
            f"CAMRA_RENDER_BUDGET_GB."
        )


def would_refuse(path: str, fields: Sequence[str],
                 qc_threshold: Optional[int] = DEFAULT_QC_THRESHOLD,
                 view: str = "scan") -> bool:
    """Would rendering these fields here be turned down for want of memory?

    Reads the NetCDF header only, so the scan page can ask before drawing
    anything and point at the cluster instead of just showing the refusal.
    """
    wanted = list(fields)
    if qc_threshold is not None:
        wanted += [f"QC_{name}" for name in fields]
    try:
        _check_memory_budget(path, wanted, _memory_multiplier(view))
    except RenderError:
        return True
    except Exception:                       # noqa: BLE001
        return False
    return False


def _build_gatefilter(radar, fields: Sequence[str], qc_threshold: Optional[int]):
    """Exclude gates whose companion ``QC_<field>`` exceeds the threshold."""
    import pyart

    gatefilter = pyart.filters.GateFilter(radar)
    if qc_threshold is None:
        return gatefilter
    for name in fields:
        qc_name = f"QC_{name}"
        if qc_name in radar.fields:
            gatefilter.exclude_above(qc_name, qc_threshold)
    return gatefilter


def _field_limits(radar, name: str) -> tuple:
    """Colour limits for a field, preferring those stored in the file."""
    style = FIELD_STYLES.get(name, {})
    vmin, vmax = style.get("vmin"), style.get("vmax")

    meta = radar.fields.get(name, {})
    lower = meta.get("field_limit_lower")
    upper = meta.get("field_limit_upper")
    if lower is not None and upper is not None:
        try:
            return float(lower), float(upper)
        except (TypeError, ValueError):
            pass

    if vmin is None or vmax is None:
        data = np.ma.masked_invalid(meta.get("data", np.array([])))
        if data.count():
            vmin = float(np.percentile(data.compressed(), 2))
            vmax = float(np.percentile(data.compressed(), 98))
        else:
            vmin, vmax = -1.0, 1.0
    return float(vmin), float(vmax)


def available_fields(path: str) -> list:
    """Plottable field names in a file, QC companions excluded.

    Reads only the NetCDF header: opening a multi-hundred-megabyte file through
    Py-ART just to list its variables would load every field into memory.
    """
    import netCDF4

    skip = {
        "time", "range", "azimuth", "elevation", "sweep_number", "fixed_angle",
        "sweep_start_ray_index", "sweep_end_ray_index", "sweep_mode", "prt",
        "pulse_width", "latitude", "longitude", "altitude", "altitude_agl",
        "time_coverage_start", "time_coverage_end", "time_reference",
        "volume_number", "radar_beam_width_h", "radar_beam_width_v",
        "frequency",
    }
    try:
        with _NETCDF_LOCK, netCDF4.Dataset(path) as ds:
            # Aliased for the old archive only, because this is what the
            # checkboxes offer and the reader renames the same fields on the
            # way in: offering the file's own "ZED_H" would ask for a field
            # that, by the time it reached _draw, was called DBZ_H. The map
            # is not applied to CfRadial files, where short names such as
            # "v" could plausibly mean something else.
            alias = (CHILBOLTON_FIELD_ALIASES if _is_chilbolton_cf(ds)
                     else {})
            return sorted(
                alias.get(name, name)
                for name, var in ds.variables.items()
                if var.ndim >= 2 and name not in skip
                and not name.startswith("QC_")
            )
    except Exception as exc:  # noqa: BLE001
        raise RenderError(f"could not read {Path(path).name}: {exc}") from exc


def _angle_axis(mode: str) -> str:
    """Which angle identifies a sweep of this mode: ``"az"`` or ``"el"``.

    An RHI holds its azimuth and sweeps in elevation, so the azimuth names it;
    everything else holds its elevation.
    """
    return "az" if "rhi" in (mode or "").lower() else "el"


def _circular_mean(degrees) -> float:
    """Mean of a set of angles in degrees, safe across the 0/360 seam.

    A plain mean of an RHI that sits at 359.8/0.1 would report 180 - pointing
    the readout at the exact opposite side of the sky.
    """
    radians = np.deg2rad(np.asarray(degrees, dtype=float))
    angle = np.rad2deg(np.arctan2(np.sin(radians).mean(),
                                  np.cos(radians).mean()))
    return float(angle % 360.0)


def _derive_angle(azimuth, elevation, axis: str) -> float:
    """The angle that identifies a sweep, taken from its rays.

    Deliberately not ``fixed_angle``: in the PICASSO manual volumes that
    variable holds the mean *elevation* even for sweeps the same file labels
    ``manual_rhi``, so trusting it puts a number in the readout that
    contradicts the figure beside it. The rays cannot be wrong in that way.
    """
    if axis == "az":
        return round(_circular_mean(azimuth), 2)
    return round(float(np.median(np.asarray(elevation, dtype=float))), 2)


def sweep_inventory(path: str) -> dict:
    """Cached wrapper around :func:`_sweep_inventory_uncached`.

    Keyed on the file's mtime as well as its path, so a reprocessed file is
    re-read rather than remembered wrongly. Worth caching because following
    an azimuth along the time axis asks for the inventory of every frame in
    the series, and on Lustre each of those is a ~60 ms open - which would
    otherwise be paid again on every pass of a playback.
    """
    try:
        mtime = os.path.getmtime(path)
    except OSError:
        mtime = 0.0
    held = _sweep_inventory_cached(path, mtime)
    # Copied out, because callers treat this as their own dict and a cached
    # one they mutated would poison every later reader of the same file.
    return {key: (list(value) if isinstance(value, list) else value)
            for key, value in held.items()}


@lru_cache(maxsize=4096)
def _sweep_inventory_cached(path: str, mtime: float) -> dict:
    return _sweep_inventory_uncached(path)


def _sweep_inventory_uncached(path: str) -> dict:
    """What sweeps a CfRadial file holds, from its header alone.

    Multi-sweep volumes are common in CCREST-M and PICASSO - 16, 25, even 51
    sweeps in one file - and the page has to know how many there are before
    it can offer a way through them. The deep scan records this too, but it
    only covers part of the tree and takes twenty minutes; this takes
    milliseconds, so the page need never be ignorant of it.

    Returns ``{"n_sweeps": int, "angles": [float], "axes": [str],
    "modes": [str]}``. ``angles[i]`` is the angle that identifies sweep *i* -
    its azimuth if it is an RHI, otherwise its elevation - and ``axes[i]``
    says which of the two it is, so the page can label it rather than show a
    bare number whose meaning changes from sweep to sweep.
    """
    import netCDF4

    out = {"n_sweeps": 1, "angles": [], "axes": [], "modes": []}
    try:
        with _NETCDF_LOCK, netCDF4.Dataset(path) as ds:
            # A file with no sweep dimension at all is one sweep; some of the
            # CCREST-M time-series files are written that way.
            n = len(ds.dimensions["sweep"]) if "sweep" in ds.dimensions else 1
            n = max(int(n), 1)
            out["n_sweeps"] = n
            if "sweep_mode" in ds.variables:
                for row in ds.variables["sweep_mode"][:]:
                    out["modes"].append(_decode_cf_string(row))
            out["axes"] = [
                _angle_axis(out["modes"][i] if i < len(out["modes"]) else "")
                for i in range(n)
            ]

            have_rays = all(name in ds.variables for name in (
                "sweep_start_ray_index", "sweep_end_ray_index",
                "azimuth", "elevation"))
            if have_rays:
                starts = ds.variables["sweep_start_ray_index"][:]
                ends = ds.variables["sweep_end_ray_index"][:]
                azimuth = ds.variables["azimuth"][:]
                elevation = ds.variables["elevation"][:]
                for i in range(min(n, len(starts), len(ends))):
                    a, b = int(starts[i]), int(ends[i]) + 1
                    out["angles"].append(_derive_angle(
                        azimuth[a:b], elevation[a:b], out["axes"][i]))

            # Only if the ray angles are missing: better a declared angle than
            # none, even though it is the one that can disagree with the plot.
            if len(out["angles"]) < n and "fixed_angle" in ds.variables:
                declared = ds.variables["fixed_angle"][:]
                for i in range(len(out["angles"]), min(n, len(declared))):
                    out["angles"].append(round(float(declared[i]), 2))
    except Exception:                           # noqa: BLE001
        # Never fatal: the page falls back to a plain sweep number box.
        pass
    return out


#: How far, in degrees, a sweep may sit from the angle being followed and
#: still count as the same one. The volumes this matters for step 15-25
#: degrees between sweeps, and the same nominal azimuth wobbles by about
#: 0.01 between files, so anything in between separates them cleanly.
ANGLE_LOCK_TOLERANCE = 3.0


def angle_difference(a: float, b: float) -> float:
    """Smallest separation between two angles in degrees, the short way round.

    Azimuth 0 and azimuth 360 are the same direction, and CAMRa writes both
    - the same WOEST volume lists its first sweep as 0.0 in one file and
    360.0 in the next - so a plain subtraction would call them 360 apart and
    refuse to follow one into the other.
    """
    gap = abs(float(a) - float(b)) % 360.0
    return min(gap, 360.0 - gap)


def resolve_sweep(path: str, sweep: int, lock_angle: Optional[float] = None,
                  lock_axis: str = "",
                  tolerance: float = ANGLE_LOCK_TOLERANCE) -> dict:
    """Which sweep of this file to draw, following an angle where asked.

    Stepping along the time axis by *sweep number* assumes every file in a
    series holds the same sweeps in the same order, and they do not. A WOEST
    RHI volume normally holds 20 azimuths, but 2023-06-13 13:41 holds 18 -
    44 and 60 degrees are missing - so from that frame on, sweep 2 is 80
    degrees where it had been 44, and an animation meant to follow one
    azimuth silently swings to another.

    Given ``lock_angle``/``lock_axis`` this picks the sweep nearest that
    angle on that axis instead, and reports what it found:

    ``sweep``    the sweep to draw
    ``matched``  whether it is the locked angle rather than a fallback
    ``angle``    that sweep's own angle, or None if the file has no inventory
    ``axis``     ``"az"`` or ``"el"`` for it

    When nothing is within ``tolerance`` the requested number is used, which
    is what the page did before any of this - the frame genuinely has no
    such sweep, and ``matched`` is False so the caller can say so rather
    than present another azimuth as if it were the one asked for.
    """
    inventory = sweep_inventory(path)
    n_sweeps = max(1, int(inventory.get("n_sweeps") or 1))
    angles = inventory.get("angles") or []
    axes = inventory.get("axes") or []

    def described(index: int) -> dict:
        return {
            "sweep": index,
            "matched": False,
            "angle": angles[index] if index < len(angles) else None,
            "axis": axes[index] if index < len(axes) else "",
            "n_sweeps": n_sweeps,
        }

    fallback = min(max(int(sweep), 0), n_sweeps - 1)
    if lock_angle is None or not angles:
        return described(fallback)

    best, best_gap = None, None
    for index in range(min(n_sweeps, len(angles))):
        # Only ever match like with like: an elevation of 1.5 and an azimuth
        # of 1.5 are not the same sweep, and a PICASSO "manual" volume holds
        # both kinds in one file.
        if lock_axis and index < len(axes) and axes[index] != lock_axis:
            continue
        gap = angle_difference(angles[index], lock_angle)
        if best_gap is None or gap < best_gap:
            best, best_gap = index, gap

    if best is None or best_gap > tolerance:
        return described(fallback)
    found = described(best)
    found["matched"] = True
    return found


def render_sweep(
    path: str,
    fields: Sequence[str] = DEFAULT_FIELDS,
    sweep: int = 0,
    scan_type: str = "",
    qc_threshold: Optional[int] = DEFAULT_QC_THRESHOLD,
    max_range_km: Optional[float] = None,
    max_height_km: float = 12.0,
    ncols: int = 2,
    dpi: int = 110,
    theme: str = "light",
    zoom: Optional[dict] = None,
    basemap: str = "off",
    use_cache: bool = True,
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> bytes:
    """Render one sweep as a multi-panel PNG and return the image bytes.

    ``scan_type`` comes from the index (``ppi``/``rhi``/``vpt``...). Py-ART
    reports ``scan_type == 'other'`` for these files, so the caller's value is
    used to choose between a PPI and an RHI display.

    ``view`` is one of :data:`VIEWS`: the scan's own geometry, or time
    against range for this sweep or for the whole file.

    ``show_angles`` adds a strip below the panels tracing where the antenna
    was pointing against time, azimuth and elevation together.

    ``angle_order`` hands the rays to the renderer sorted by increasing
    angle instead of in the order they were collected. Rendering in
    collected order is the default, and it makes the picture depend on
    which way the dish was travelling -- about 21% of the pixels, at
    CAMRa's ray spacing, through :func:`_rays_in_angle_order`'s
    boundary-pixel argument. Setting this removes that, so a difference
    between two opposed sweeps can be read as the antenna rather than the
    renderer. The data, the geometry and the angles are identical either
    way; only which ray wins a shared pixel changes.

    ``zoom`` is an optional ``{xmin, xmax, ymin, ymax}`` window in data
    coordinates, applied to every panel. Both axes are kilometres in the
    scan views; in a time-range view the x axis is seconds from the first
    ray drawn.
    """
    return _render_cached(
        path, fields, sweep, scan_type, qc_threshold, max_range_km,
        max_height_km, ncols, dpi, theme, zoom, basemap, use_cache, view,
        show_angles, angle_order, equal_axes, ray_x, ray_y,
        ray_from, ray_to, ray_angle,
    )[0]


def render_geometry(
    path: str,
    fields: Sequence[str] = DEFAULT_FIELDS,
    sweep: int = 0,
    scan_type: str = "",
    qc_threshold: Optional[int] = DEFAULT_QC_THRESHOLD,
    max_range_km: Optional[float] = None,
    max_height_km: float = 12.0,
    ncols: int = 2,
    dpi: int = 110,
    theme: str = "light",
    zoom: Optional[dict] = None,
    basemap: str = "off",
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> dict:
    """Pixel box and data limits of each panel in the rendered figure.

    The browser needs this to turn a drag over the image into a zoom window
    in the panel's own units. It is produced by the same render that makes
    the PNG and cached beside it, so asking for it after displaying the
    image is free.
    """
    return _render_cached(
        path, fields, sweep, scan_type, qc_threshold, max_range_km,
        max_height_km, ncols, dpi, theme, zoom, basemap, True, view,
        show_angles, angle_order, equal_axes, ray_x, ray_y,
        ray_from, ray_to, ray_angle,
    )[1]


def cached_sweeps(
    path: str,
    fields: Sequence[str] = DEFAULT_FIELDS,
    n_sweeps: int = 1,
    scan_type: str = "",
    qc_threshold: Optional[int] = DEFAULT_QC_THRESHOLD,
    max_range_km: Optional[float] = None,
    max_height_km: float = 12.0,
    ncols: int = 2,
    dpi: int = 110,
    theme: str = "light",
    zoom: Optional[dict] = None,
    basemap: str = "off",
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> list:
    """Which sweeps of this file are already in the figure cache.

    The page uses this to decide what it may fetch ahead of the user. It
    cannot tell from timings alone: over a slow link a *cached* figure also
    takes a few hundred milliseconds to arrive, so "it came back quickly"
    measures the network, not whether the server has the figure. Asking
    outright is both exact and cheaper - no file is opened, just one
    `stat` per sweep against a name we can compute.
    """
    try:
        mtime = os.path.getmtime(path)
    except OSError:
        return []
    ready = []
    for sweep in range(max(1, int(n_sweeps))):
        # Normalised exactly as the renderer does, or the page would be told
        # a frame is missing that is in fact cached under another sweep's
        # number - and would then fetch it ahead of what the user asked for.
        this_view, this_sweep, this_basemap = _normalise_view(
            view, sweep, basemap)
        key = _cache_key(
            path=path, mtime=mtime, fields=",".join(fields), sweep=this_sweep,
            scan_type=scan_type, qc=qc_threshold, rng=max_range_km,
            hgt=max_height_km, ncols=ncols, dpi=dpi, theme=theme,
            zoom=_zoom_key(zoom), cmw=_HAVE_CMWEATHER, bm=this_basemap,
            view=this_view, ang=bool(show_angles),
            aord=bool(angle_order), eqax=bool(equal_axes),
            rayx=ray_x, rayy=ray_y,
            rfrom=ray_from, rto=ray_to,
            rang=ray_angle,
            rev=_RENDERER_REVISION,
        )
        if _cache_path(key).exists():
            ready.append(sweep)
    return ready


def _render_cached(
    path: str,
    fields: Sequence[str],
    sweep: int,
    scan_type: str,
    qc_threshold: Optional[int],
    max_range_km: Optional[float],
    max_height_km: float,
    ncols: int,
    dpi: int,
    theme: str,
    zoom: Optional[dict],
    basemap: str,
    use_cache: bool,
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> tuple:
    """Return ``(png_bytes, geometry)``, rendering only if not already cached."""
    try:
        mtime = os.path.getmtime(path)
    except OSError as exc:
        raise RenderError(f"file not available: {path}") from exc

    view, sweep, basemap = _normalise_view(view, sweep, basemap)
    key = _cache_key(
        path=path, mtime=mtime, fields=",".join(fields), sweep=sweep,
        scan_type=scan_type, qc=qc_threshold, rng=max_range_km,
        hgt=max_height_km, ncols=ncols, dpi=dpi, theme=theme,
        zoom=_zoom_key(zoom), cmw=_HAVE_CMWEATHER, bm=basemap,
        view=view, ang=bool(show_angles),
            aord=bool(angle_order), eqax=bool(equal_axes),
            rayx=ray_x, rayy=ray_y,
            rfrom=ray_from, rto=ray_to,
            rang=ray_angle,
            rev=_RENDERER_REVISION,
    )
    cached = _cache_path(key)
    meta_path = cached.with_suffix(".json")

    def read_cached():
        try:
            image = cached.read_bytes()
            meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
            return image, meta
        except (OSError, ValueError):
            return None

    if use_cache and cached.exists():
        hit = read_cached()
        if hit is not None:
            return hit

    with _RENDER_LOCK:
        # Re-check: another thread may have rendered this very frame while we
        # waited, which is common when the slider prefetches.
        if use_cache and cached.exists():
            hit = read_cached()
            if hit is not None:
                return hit
        try:
            image, meta = _render_sweep_uncached(
                path, fields, sweep, scan_type, qc_threshold,
                max_range_km, max_height_km, ncols, dpi, theme, zoom,
                basemap, view, show_angles, angle_order, equal_axes,
                ray_x, ray_y, ray_from, ray_to, ray_angle,
            )
        finally:
            # Matplotlib figures and Py-ART radar objects are woven through
            # with reference cycles, so returning from the render does not
            # free them -- only the cyclic collector does. Its thresholds
            # count allocations, and a numpy array holding half a gigabyte
            # counts as one, so it can go many renders without running.
            #
            # Measured before this was added: RSS climbed about 0.6 GB per
            # render of a 662 MB file and reached 4 GB by the sixth, which
            # is how a long-lived server gets itself killed on a shared
            # machine. Collecting here costs a fraction of a render and
            # happens while the lock is held, so nothing else is waiting on
            # the memory in the meantime.
            gc.collect()

    if use_cache:
        try:
            tmp = cached.with_suffix(".tmp")
            tmp.write_bytes(image)
            tmp.replace(cached)
            meta_path.write_text(json.dumps(meta))
        except OSError:
            pass
    return image, meta


def _zoom_key(zoom: Optional[dict]) -> str:
    if not zoom:
        return ""
    return ",".join(
        f"{k}={zoom.get(k)}" for k in ("xmin", "xmax", "ymin", "ymax")
    )


def _render_sweep_uncached(
    path: str,
    fields: Sequence[str],
    sweep: int,
    scan_type: str,
    qc_threshold: Optional[int],
    max_range_km: Optional[float],
    max_height_km: float,
    ncols: int,
    dpi: int,
    theme: str = "light",
    zoom: Optional[dict] = None,
    basemap: str = "off",
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> tuple:
    """Draw one sweep. Callers must hold ``_RENDER_LOCK``.

    The dark theme uses matplotlib's ``dark_background`` style, matching the
    ``--dark`` option of the quicklook scripts. That style sets global
    rcParams, which is only safe because rendering is serialised.
    """
    if theme == "dark":
        with matplotlib.style.context("dark_background"):
            return _draw(path, fields, sweep, scan_type, qc_threshold,
                         max_range_km, max_height_km, ncols, dpi, zoom,
                         basemap, "dark", view, show_angles,
                         angle_order, equal_axes, ray_x, ray_y,
                         ray_from, ray_to, ray_angle)
    return _draw(path, fields, sweep, scan_type, qc_threshold,
                 max_range_km, max_height_km, ncols, dpi, zoom,
                 basemap, "light", view, show_angles,
                 angle_order, equal_axes, ray_x, ray_y,
                 ray_from, ray_to, ray_angle)


# --------------------------------------------------------------------------
# Base maps on PPI panels
# --------------------------------------------------------------------------
#
# A PPI is a map, but Py-ART draws it in kilometres east/north of the radar
# rather than on a cartopy GeoAxes. Rather than switch to RadarMapDisplay -
# which would move every panel into projected coordinates and break the
# drag-to-zoom, the kilometre axis limits and the panel geometry the page
# publishes - the coastline is brought the other way, into kilometres from
# the radar, and drawn on the ordinary axes.
#
# The transform used is Py-ART's own azimuthal equidistant one, on the same
# 6370997 m sphere its antenna_to_cartesian uses. That is the exact inverse
# of how the data got onto these axes, so the coastline cannot drift against
# the echoes the way an ellipsoidal transform would (~0.2%, about 400 m at
# 200 km range).

#: What can be drawn under or over a PPI. ``land`` implies ``coast``.
BASEMAPS = ("off", "coast", "land")

#: Natural Earth layers, as (category, name) pairs at 10 m resolution. 10 m is
#: the only sensible resolution here: a 100 km PPI is a very small part of the
#: world, and at 50 m the Hampshire coast is a handful of line segments.
_NE_COASTLINE = ("physical", "coastline")
_NE_LAKES = ("physical", "lakes")
_NE_LAND = ("physical", "land")

#: Ink for the overlay, per theme: (land fill, water fill, coastline).
_BASEMAP_COLOURS = {
    "light": ("#ece7dd", "#dce8f0", "#7a7a7a"),
    # Further apart than the light pair looks, because these sit against a
    # black figure where a few percent of lightness is hard to see.
    "dark": ("#3b4049", "#16202c", "#9aa2ab"),
}


#: Serialises the one-off fetch. The dev server is threaded, and two renders
#: asking for the coastline at once would otherwise have cartopy unpack the
#: same zip into the same directory twice.
_MAP_DOWNLOAD_LOCK = threading.Lock()

#: Layers this process has already tried and failed to fetch. Without it a
#: site with no outbound route would pay the whole timeout again on every
#: frame of a playback.
_MAP_DOWNLOAD_FAILED: set = set()

#: Set False by the LOTUS worker. ``None`` means "decide from the config".
_MAP_DOWNLOAD_OVERRIDE: Optional[bool] = None


def set_map_downloads(allowed: bool) -> None:
    """Allow or forbid fetching missing Natural Earth layers in this process.

    The pre-render worker calls this with ``False``. Compute nodes have no
    route off site, so the fetch could not succeed there, and it would not
    fail quickly either - it would stall the task until the connection timed
    out, once per task.
    """
    global _MAP_DOWNLOAD_OVERRIDE
    _MAP_DOWNLOAD_OVERRIDE = bool(allowed)


def map_downloads_allowed() -> bool:
    """Whether this process may fetch a layer it has not got."""
    if _MAP_DOWNLOAD_OVERRIDE is not None:
        return _MAP_DOWNLOAD_OVERRIDE
    setting = str(MAP_DOWNLOAD).strip().lower()
    if setting == "never":
        return False
    if setting == "always":
        return True
    # "auto": anything running as a SLURM job is on a compute node.
    return not any(key in os.environ
                   for key in ("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID"))


def _cached_natural_earth(category: str, name: str,
                          resolution: str) -> Optional[Path]:
    """Where a layer would be on disk, if it is there. Never fetches."""
    try:
        import cartopy
    except ImportError:
        return None
    roots = [cartopy.config.get(key)
             for key in ("pre_existing_data_dir", "data_dir")]
    for root in roots:
        if not root:
            continue
        candidate = (Path(root) / "shapefiles" / "natural_earth" / category
                     / f"ne_{resolution}_{name}.shp")
        if candidate.is_file():
            return candidate
    return None


def _fetch_natural_earth(category: str, name: str,
                         resolution: str) -> Optional[Path]:
    """Download one layer through cartopy, with a deadline. ``None`` on failure.

    cartopy's ``natural_earth()`` uses ``urlopen`` with no timeout, so on a
    host that can route but gets no answer it can block indefinitely. Running
    it on a throwaway daemon thread and waiting with a deadline means the
    worst case is one slow render, not a stuck worker: if the deadline
    passes, this gives up and the thread is left to finish or die with the
    process. A later render finds whatever it managed to write.
    """
    result: dict = {}

    def run():
        try:
            from cartopy.io import shapereader
            result["path"] = Path(shapereader.natural_earth(
                resolution=resolution, category=category, name=name))
        except Exception as exc:                    # noqa: BLE001
            result["error"] = exc

    print(f"camra: fetching Natural Earth {resolution} {category}/{name} "
          f"(one-off, up to {MAP_DOWNLOAD_TIMEOUT:.0f}s)",
          file=sys.stderr, flush=True)
    thread = threading.Thread(target=run, daemon=True,
                              name=f"ne-fetch-{name}")
    started = time.time()
    thread.start()
    thread.join(MAP_DOWNLOAD_TIMEOUT)

    if thread.is_alive():
        print(f"camra: Natural Earth {category}/{name} still downloading "
              f"after {MAP_DOWNLOAD_TIMEOUT:.0f}s; drawing without it",
              file=sys.stderr, flush=True)
        return None
    if "error" in result:
        print(f"camra: could not fetch Natural Earth {category}/{name}: "
              f"{result['error']}", file=sys.stderr, flush=True)
        return None
    path = result.get("path")
    if path and path.is_file():
        print(f"camra: Natural Earth {category}/{name} ready in "
              f"{time.time() - started:.1f}s -> {path}",
              file=sys.stderr, flush=True)
        return path
    return None


def _natural_earth_path(category: str, name: str,
                        resolution: str = "10m") -> Optional[Path]:
    """Local path of a Natural Earth layer, fetching it once if allowed.

    Where this runs decides whether it may fetch: the web server has
    outbound access and downloads on first use, the LOTUS worker does not
    and draws without a coastline instead. See :func:`map_downloads_allowed`.
    """
    found = _cached_natural_earth(category, name, resolution)
    if found is not None:
        return found

    key = (category, name, resolution)
    if key in _MAP_DOWNLOAD_FAILED or not map_downloads_allowed():
        return None

    with _MAP_DOWNLOAD_LOCK:
        # Another thread may have fetched it while this one waited, or
        # given up on it.
        found = _cached_natural_earth(category, name, resolution)
        if found is not None:
            return found
        if key in _MAP_DOWNLOAD_FAILED:
            return None
        found = _fetch_natural_earth(category, name, resolution)
        if found is None:
            _MAP_DOWNLOAD_FAILED.add(key)
        return found


def basemap_available() -> bool:
    """Whether the page should offer the base-map control.

    True when the coastline is already on disk, and also when this process
    is allowed to fetch it - in that case the feature does work, it just
    pays for itself the first time somebody uses it. Checked afresh each
    time rather than cached, so a layer that arrives mid-session is noticed.
    """
    if _cached_natural_earth(*_NE_COASTLINE, "10m") is not None:
        return True
    return (map_downloads_allowed()
            and (*_NE_COASTLINE, "10m") not in _MAP_DOWNLOAD_FAILED)


@lru_cache(maxsize=64)
def _ne_near_radar(category: str, name: str, resolution: str,
                   lat0: float, lon0: float, radius_km: float) -> tuple:
    """Natural Earth geometry near the radar, in kilometres from it.

    Returns ``(lines, polygons)``: a tuple of ``(N, 2)`` vertex arrays and a
    tuple of matplotlib ``Path`` objects. Cached because reading the 10 m
    coastline shapefile takes about half a second, which would otherwise be
    paid again on every frame of a playback.
    """
    from matplotlib.path import Path as MplPath

    shp = _natural_earth_path(category, name, resolution)
    if shp is None:
        return (), ()

    try:
        import shapely.geometry as sgeom
        from cartopy.io import shapereader
        from pyart.core import geographic_to_cartesian_aeqd
    except ImportError:
        return (), ()

    # A generous bounding box in degrees. Clipping before projecting keeps
    # this to the dozen or so coastline pieces that are actually nearby,
    # rather than every island on earth.
    dlat = radius_km * 1.2 / 111.0
    dlon = dlat / max(math.cos(math.radians(lat0)), 0.2)
    bbox = sgeom.box(lon0 - dlon, lat0 - dlat, lon0 + dlon, lat0 + dlat)

    def to_km(coords) -> np.ndarray:
        arr = np.asarray(coords, dtype="float64")
        x, y = geographic_to_cartesian_aeqd(arr[:, 0], arr[:, 1], lon0, lat0)
        return np.column_stack([np.asarray(x) / 1000.0, np.asarray(y) / 1000.0])

    def to_path(polygon) -> MplPath:
        verts, codes = [], []
        for ring in [polygon.exterior, *polygon.interiors]:
            pts = to_km(ring.coords)
            if len(pts) < 3:
                continue
            ring_codes = np.full(len(pts), MplPath.LINETO, dtype=np.uint8)
            ring_codes[0] = MplPath.MOVETO
            ring_codes[-1] = MplPath.CLOSEPOLY
            verts.append(pts)
            codes.append(ring_codes)
        if not verts:
            return None
        return MplPath(np.vstack(verts), np.concatenate(codes))

    lines, polygons = [], []
    try:
        for geom in shapereader.Reader(shp).geometries():
            if not geom.intersects(bbox):
                continue
            clipped = geom.intersection(bbox)
            if clipped.is_empty:
                continue
            for part in getattr(clipped, "geoms", [clipped]):
                if part.is_empty:
                    continue
                if part.geom_type == "Polygon":
                    made = to_path(part)
                    if made is not None:
                        polygons.append(made)
                elif part.geom_type == "LineString":
                    pts = to_km(part.coords)
                    if len(pts) > 1:
                        lines.append(pts)
    except Exception:                               # noqa: BLE001
        # A corrupt or half-downloaded shapefile must not take the render
        # with it; the panel is still perfectly readable without a coast.
        return (), ()
    return tuple(lines), tuple(polygons)


def _overlay_basemap(ax, lat0: float, lon0: float, style: str,
                     theme: str) -> None:
    """Draw the coastline, and optionally filled land, on one PPI panel.

    Must be called *after* the panel's limits are final: the radius it reads
    from them decides how much geometry is fetched, and keeping the fetch
    local is what makes this cheap enough to do on every frame.
    """
    from matplotlib.collections import LineCollection, PathCollection

    if style not in ("coast", "land"):
        return

    # CAMRa's CfRadial files store longitude as 0-360 (Chilbolton is
    # 358.5616), and Py-ART hands that through unchanged. Natural Earth is
    # -180..180, so without this the bounding box is cut 360 degrees away
    # from the radar, matches nothing, and the panel comes back with a sea
    # colour and no coast on it - which looks like a broken overlay rather
    # than a coordinate convention. The old Chilbolton reader normalises on
    # the way in, so this is the only place the two conventions meet.
    lon0 = ((lon0 + 180.0) % 360.0) - 180.0

    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    radius = max(abs(xmin), abs(xmax), abs(ymin), abs(ymax))
    if not np.isfinite(radius) or radius <= 0:
        return
    # Rounded up to a 25 km step so that panning along a series, where the
    # limits wobble by a kilometre or two, keeps hitting the same cache entry.
    radius = float(math.ceil(radius / 25.0) * 25.0)

    land_fill, water_fill, coast_ink = _BASEMAP_COLOURS.get(
        theme, _BASEMAP_COLOURS["light"])

    if style == "land":
        # Beneath the data (zorder < 1, where Py-ART's mesh sits), so it
        # shows through only where there is no echo. That is the point of
        # it: somewhere for the gaps to be land or sea rather than blank.
        ax.set_facecolor(water_fill)
        _, land = _ne_near_radar(*_NE_LAND, "10m", lat0, lon0, radius)
        if land:
            ax.add_collection(PathCollection(
                list(land), facecolors=land_fill, edgecolors="none",
                zorder=0.4), autolim=False)
        _, lakes = _ne_near_radar(*_NE_LAKES, "10m", lat0, lon0, radius)
        if lakes:
            ax.add_collection(PathCollection(
                list(lakes), facecolors=water_fill, edgecolors="none",
                zorder=0.5), autolim=False)

    segments = []
    for category, name in (_NE_COASTLINE, _NE_LAKES):
        lines, polygons = _ne_near_radar(category, name, "10m",
                                         lat0, lon0, radius)
        segments.extend(lines)
        # The lakes layer is polygons; their outlines are shoreline too.
        # to_polygons() splits a compound path back into one array per ring,
        # so an island in a lake does not get joined to the lake's own shore
        # by a line straight across the water.
        for polygon in polygons:
            segments.extend(polygon.to_polygons(closed_only=False))
    if segments:
        # Over the data rather than under it, so a coast stays visible
        # through heavy precipitation - thin and grey enough not to compete
        # with the field being read.
        ax.add_collection(LineCollection(
            segments, colors=coast_ink, linewidths=0.7, alpha=0.85,
            zorder=4.0), autolim=False)


def _rays_in_angle_order(sweep_radar):
    """Rays ordered by increasing angle, whichever way the dish was going.

    Opt-in, through ``angleorder=1``.  The default is to draw the rays in
    the order the dish collected them, so this is what a reader asks for
    when they want two opposed sweeps to be comparable rather than a
    faithful record of one sweep.

    pcolormesh draws one quadrilateral per ray, in index order, and at
    CAMRa's ray spacing those quadrilaterals are narrower than a screen
    pixel: 0.2 deg is 107 m at 30 km, well under the ~160 m a pixel covers
    on a 40 km plot.  Neighbouring cells therefore overlap, and which one
    owns a boundary pixel is decided by which was drawn second.  Reverse
    the order and the other one wins.

    That makes the picture depend on the direction the antenna was
    travelling, which matters because a volume alternates direction every
    sweep.  Measured on a 1645-ray DYMECS PPI: storing the identical scan
    backwards changes 24% of the pixels, with no displacement at all -- the
    best whole-image shift between the two renderings is zero, so it is not
    a rotation, just boundary speckle swapping sides.  Animated, it reads
    as the whole field shimmering from frame to frame.

    Reversing the decreasing scans fixes it: both directions then rasterise
    identically (0 pixels differ).  Reversal rather than a sort on azimuth,
    because a sector crossing north sorts into two pieces and would leave
    one absurdly wide cell bridging the gap; reversing keeps neighbouring
    rays neighbouring.

    Nothing here changes the data or the geometry, only the order the rays
    are handed to the renderer in.

    Reordering is the only remedy that works, so anyone wanting a
    direction-independent picture has to come through here; there is no
    renderer setting that will do it instead.  Measured on the same scan,
    drawn in collected order: antialiasing off, 21.45% of pixels differ
    between the two directions; snapping on, 21.45%; both, 21.45% -- none
    of them changes a single pixel.  Supersampling only crawls, 17.4% at
    twice the dpi and 14.9% at three times, because the cells are below a
    pixel almost everywhere on the panel: 0.06 px at 2 km, 0.31 px at
    10 km, 0.94 px at 30 km.  Resolving the inner rings would take some
    sixteen times the dpi.
    """
    if getattr(sweep_radar, "nsweeps", 1) != 1:
        # Several sweeps in one object means several directions; there is
        # no single order to put them in, and the views that load the file
        # whole are time plots rather than maps anyway.
        return sweep_radar
    try:
        azimuth = np.asarray(sweep_radar.azimuth["data"], float)
        elevation = np.asarray(sweep_radar.elevation["data"], float)
    except (AttributeError, KeyError, TypeError):
        return sweep_radar
    if azimuth.size < 3 or elevation.shape != azimuth.shape:
        return sweep_radar

    # Whichever axis the dish was actually driving: azimuth for a PPI,
    # elevation for an RHI, where the cells are stacked in elevation and
    # the same boundary-pixel argument applies.  Azimuth is unwrapped
    # first so a sector crossing north reads as one monotone run.
    swept = np.unwrap(np.deg2rad(azimuth)) * 180.0 / np.pi
    step = np.diff(swept if np.ptp(swept) >= np.ptp(elevation)
                   else elevation)
    if not np.isfinite(step).any() or np.nanmedian(step) >= 0:
        return sweep_radar

    # Shallow copy, then rebind only the per-ray dictionaries.  A deepcopy
    # would duplicate every field, and these files run to hundreds of
    # megabytes.  ``[::-1]`` is a view, so the reversal itself costs
    # nothing; the arrays are never written through.
    flipped = copy.copy(sweep_radar)
    nrays = azimuth.shape[0]

    def reversed_block(block):
        data = block.get("data")
        if data is None or np.shape(data)[:1] != (nrays,):
            return block
        spun = dict(block)
        spun["data"] = data[::-1]
        return spun

    for attr in ("azimuth", "elevation", "time", "scan_rate",
                 "antenna_transition"):
        block = getattr(flipped, attr, None)
        if isinstance(block, dict):
            setattr(flipped, attr, reversed_block(block))
    flipped.fields = {name: reversed_block(block)
                      for name, block in sweep_radar.fields.items()}
    return flipped


def _draw(
    path: str,
    fields: Sequence[str],
    sweep: int,
    scan_type: str,
    qc_threshold: Optional[int],
    max_range_km: Optional[float],
    max_height_km: float,
    ncols: int,
    dpi: int,
    zoom: Optional[dict] = None,
    basemap: str = "off",
    theme: str = "light",
    view: str = "scan",
    show_angles: bool = False,
    angle_order: bool = False,
    equal_axes: bool = False,
    ray_x: Optional[float] = None,
    ray_y: Optional[float] = None,
    ray_from: Optional[float] = None,
    ray_to: Optional[float] = None,
    ray_angle: Optional[float] = None,
) -> tuple:
    import pyart

    view, sweep, basemap = _normalise_view(view, sweep, basemap)
    time_range = view in TIME_RANGE_VIEWS
    whole_file = view == "trange-file"
    # One ray as a line against range, rather than the sweep as a picture.
    # Needs a point to pick the ray from, so without one it is not a view
    # that can be drawn, and saying so beats quietly drawing ray zero.
    ray_view = view == "ray"
    if ray_view and ray_angle is None and (ray_x is None or ray_y is None):
        raise RenderError(
            "no ray selected - click a point in the scan view to choose one"
        )
    if ray_view:
        # The angle strip plots the antenna against time; these panels are
        # against range, so it would sit under them inviting a comparison
        # that does not hold.
        show_angles = False

    # Load only the requested fields plus the QC companions the gatefilter
    # needs; these files can be hundreds of megabytes per field set.
    wanted = list(fields)
    if qc_threshold is not None:
        wanted += [f"QC_{name}" for name in fields]

    _check_memory_budget(path, wanted, _memory_multiplier(view))
    radar = _read_radar(path, include=wanted)

    if radar.nsweeps and sweep >= radar.nsweeps:
        raise RenderError(
            f"sweep {sweep} out of range (file has {radar.nsweeps})"
        )

    present = [f for f in fields if f in radar.fields]
    if not present:
        raise RenderError(
            f"none of the requested fields are present: {', '.join(fields)}"
        )

    if whole_file:
        # The point of this view is every ray in the file on one time axis,
        # so the sweeps are deliberately not separated.
        sweep_radar = radar
    elif radar.nsweeps and radar.nsweeps > 1:
        # Must not fall back silently here: plotting the whole radar would
        # draw sweep 0 under the label of the sweep that was asked for.
        try:
            sweep_radar = radar.extract_sweeps([sweep])
        except Exception as exc:                # noqa: BLE001
            raise RenderError(
                f"could not extract sweep {sweep} of {radar.nsweeps}: {exc}"
            ) from exc
    elif sweep > 0:
        raise RenderError(f"this file has a single sweep; sweep {sweep} "
                          f"does not exist")
    else:
        sweep_radar = radar

    # Only the map renderer sees the reordered rays.  sweep_radar keeps the
    # order the rays were collected in, because the angle strip below the
    # panels plots angle against time and reversing it would draw the scan
    # running backwards, losing the very thing that strip is there to show
    # -- and the time-range views plot against time for the same reason.
    # By default the rays go to the renderer in the order the dish
    # collected them, decreasing angles and all, so the picture is a
    # faithful record of the sweep.  ``angle_order`` asks for the
    # canonical increasing-angle order instead, which costs nothing in
    # fidelity -- same data, same geometry, same angles -- and buys a
    # picture that does not depend on which way the antenna was
    # travelling.  Worth switching on when comparing two opposed sweeps,
    # where the renderer's own direction-dependent speckle would otherwise
    # sit on top of whatever real difference is being looked for.
    if time_range or not angle_order:
        render_radar = sweep_radar
    else:
        render_radar = _rays_in_angle_order(sweep_radar)

    # A window dragged across the angle strip narrows the panels to the
    # rays collected in it. Applied to render_radar alone, so sweep_radar
    # stays whole: the strip keeps tracing the entire sweep with the
    # selection shaded on it, which is what lets the window be widened
    # again afterwards, and the colour limits, the pinned plot window and
    # the heading all keep describing the sweep rather than shifting every
    # time the selection moves.
    ray_window = None
    if ray_from is not None and ray_to is not None:
        base = float(np.asarray(sweep_radar.time["data"]).ravel()[0])
        lo, hi = sorted((float(ray_from), float(ray_to)))
        render_radar, kept, total = _rays_in_time_window(
            render_radar, base, lo, hi
        )
        ray_window = (lo, hi, kept, total)

    # Built from render_radar, because the gatefilter is a per-ray mask and
    # has to be in the same order as the rays it is handed alongside.
    gatefilter = _build_gatefilter(render_radar, present, qc_threshold)
    display = pyart.graph.RadarDisplay(render_radar)

    # Geometry is a property of the sweep, not of the file. A PICASSO
    # "manual" volume mixes them: sweep 0 may be manual_rhi and sweep 1
    # manual_ppi in the same file, so deciding once from the filename draws
    # one of them in the wrong frame entirely.
    kind = _sweep_kind(sweep_radar, scan_type)
    is_rhi = kind in ("rhi", "srhi")
    is_vpt = kind in ("vpt", "fix")

    # ray_at is the angle of the ray actually chosen; ray_angle is the one
    # that was asked for, and must not be overwritten here.
    ray_index = ray_at = ray_axis = None
    if ray_view:
        if is_vpt:
            # A vertically pointing panel's x axis is time, not a geometry
            # a click can be inverted through, and every ray points the
            # same way, so there would be nothing to choose between them.
            raise RenderError(
                "ray plots are not available for vertically pointing scans"
            )
        # Picked from sweep_radar, in the order the rays were collected, so
        # the choice does not depend on whether the picture was drawn in
        # angle order: the click is in kilometres and the ray is found by
        # its angle, which is the same either way.
        # render_radar, not sweep_radar: these are the rays the picture
        # that was clicked on was drawn from, so they are the ones the
        # click can mean. It also keeps the index valid for the gatefilter
        # and the field arrays, which are built from render_radar too -
        # mixing the two silently masked one ray's gates with another
        # ray's QC when a time window was set, and raised an index error
        # outright once the index ran past the end of the subset.
        # An explicit angle wins over the clicked point: it is what ray
        # playback steps along, and what a shared link carries.
        ray_index, ray_at, ray_axis = _pick_ray(
            render_radar, is_rhi, ray_x, ray_y, angle=ray_angle
        )

    n = len(present)
    if ray_view:
        # Always a single column: the panels share one range axis, and that
        # only reads as shared if they are stacked under one another.
        ncols = 1
    ncols = max(1, min(ncols, n))
    nrows = (n + ncols - 1) // ncols
    if ray_view:
        figsize = (10.0, 1.9 * nrows + 1.1)
    elif time_range:
        # Wider than an RHI panel: a time axis carries clock labels, and a
        # whole-file record can run for an hour.
        figsize = (10.0 * ncols, 4.6 * nrows)
    elif is_rhi:
        figsize = (9.0 * ncols, 4.6 * nrows)
    else:
        figsize = (7.5 * ncols, 6.4 * nrows)
    if zoom and not is_rhi and not is_vpt and not time_range and not ray_view:
        figsize = (figsize[0], _ppi_zoom_height(zoom, nrows))

    # Object-oriented Figure rather than pyplot: pyplot keeps global
    # figure-manager state that is not safe to touch from several threads.
    if show_angles:
        # The angle trace is one strip across the foot of the figure rather
        # than another cell in the grid: it shares the data panels' time
        # axis in a time-range view, and reading that off against them only
        # works if it lies under all of them at the same width.
        rows_height = figsize[1]
        figsize = (figsize[0], rows_height + _ANGLE_ROW_IN)
        fig = Figure(figsize=figsize)
        FigureCanvasAgg(fig)
        grid = fig.add_gridspec(
            nrows + 1, ncols,
            height_ratios=[1.0] * nrows + [_ANGLE_ROW_IN / (rows_height / nrows)],
        )
        axes = [[fig.add_subplot(grid[row, col]) for col in range(ncols)]
                for row in range(nrows)]
        angle_ax = fig.add_subplot(grid[nrows, :])
    else:
        fig = Figure(figsize=figsize)
        FigureCanvasAgg(fig)
        axes = fig.subplots(nrows, ncols, squeeze=False)
        angle_ax = None
    flat_axes = [ax for row in axes for ax in row]

    title_time = _title_time(sweep_radar)
    angle = _sweep_angle(sweep_radar, is_rhi)

    # Everything a figure of this shape needs to be laid out the same way,
    # and its panels to be framed the same way. Not the file or the sweep:
    # two scans of one volume differ only in their data, which is exactly
    # the difference that must not reach the geometry.
    layout_key = (
        figsize, dpi, theme, nrows, ncols, tuple(present), n,
        bool(show_angles), kind, bool(time_range), view, bool(ray_view),
        max_range_km, max_height_km, basemap, _zoom_key(zoom),
    )

    for ax, name in zip(flat_axes, present):
        style = FIELD_STYLES.get(name, {})
        vmin, vmax = _field_limits(sweep_radar, name)
        cmap = _resolve_cmap(style.get("cmap", "viridis"))
        label = style.get("label", name)
        units = style.get("units") or sweep_radar.fields[name].get("units", "")
        colorbar_label = f"{label} ({units})" if units else label

        try:
            if ray_view:
                _plot_ray(
                    ax, render_radar, name, ray_index,
                    vmin=vmin, vmax=vmax, cmap=cmap, gatefilter=gatefilter,
                    label=label, units=units, max_range_km=max_range_km,
                    last=(name == present[-1]),
                )
            elif time_range:
                _plot_time_range(
                    fig, ax, sweep_radar, name, vmin=vmin, vmax=vmax,
                    cmap=cmap, gatefilter=gatefilter,
                    colorbar_label=colorbar_label,
                    max_range_km=max_range_km, title=f"{name}",
                )
            elif is_rhi:
                display.plot_rhi(
                    name, ax=ax, sweep=0, vmin=vmin, vmax=vmax, cmap=cmap,
                    gatefilter=gatefilter, colorbar_label=colorbar_label,
                    title=f"{name}",
                )
                ax.set_ylim(0, max_height_km)
                if max_range_km:
                    ax.set_xlim(0, max_range_km)
                elif not zoom:
                    _hold_window(ax, sweep_radar, is_rhi=True)
                if equal_axes:
                    # True geometry: a kilometre of height the same length
                    # as a kilometre of range. An RHI is normally drawn
                    # stretched - tens of kilometres of range against ten
                    # or so of height - which exaggerates every slope in
                    # the picture, so melting layers look tilted and cell
                    # tops look like spires. Undistorted the panel comes
                    # out long and shallow, which is why this is a choice
                    # and not the default.
                    ax.set_aspect("equal", adjustable="box")
            elif is_vpt:
                display.plot_vpt(
                    name, ax=ax, vmin=vmin, vmax=vmax, cmap=cmap,
                    gatefilter=gatefilter, colorbar_label=colorbar_label,
                    title=f"{name}",
                )
            else:
                display.plot_ppi(
                    name, ax=ax, sweep=0, vmin=vmin, vmax=vmax, cmap=cmap,
                    gatefilter=gatefilter, colorbar_label=colorbar_label,
                    title=f"{name}",
                )
                if max_range_km:
                    ax.set_xlim(-max_range_km, max_range_km)
                    ax.set_ylim(-max_range_km, max_range_km)
                    ax.set_aspect("equal")
                else:
                    # Autoscaled, the window is the bounding box of the rays
                    # this scan happens to hold, and that moves a little from
                    # one scan to the next: a sector ends wherever the antenna
                    # was when the last dwell closed, a tenth of a degree
                    # either way, and the ground range shortens as elevation
                    # rises. Pin it, so the radar sits at the same pixel in
                    # every scan of a series.
                    if not zoom:
                        _hold_window(ax, sweep_radar)
                    # "box" and not "datalim": a PPI panel is sized to its
                    # window, which is what made it breathe, but the cure
                    # is to hold the window rather than to let the panel
                    # rewrite it. Matplotlib ignores limits set by hand
                    # under "datalim" - it adjusts them to the box - so
                    # the two cannot both be had, and it is the window
                    # that has to be the fixed one for the radar to stay
                    # on the same pixel.
                    ax.set_aspect("equal")
        except Exception as exc:  # noqa: BLE001 - keep other panels usable
            ax.text(0.5, 0.5, f"{name}\nrender failed:\n{exc}",
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=9, color="crimson")
            ax.set_axis_off()

        # An explicit zoom window overrides the defaults above. All panels
        # share one geometry, so the same window applies to every one.
        if zoom and ray_view:
            # Range only. The stacked panels share the x axis, so a window
            # dragged on one of them means the same thing on all of them -
            # but their y axes do not: one is dBZ, the next dB and the
            # next m/s, and carrying a y window across would crop two of
            # them to an interval of a quantity they do not measure. Each
            # panel therefore keeps the colour-scale limits _plot_ray gave
            # it, so a zoom narrows the range without rescaling the
            # traces, and stepping rays or frames stays comparable.
            if zoom.get("xmin") is not None and zoom.get("xmax") is not None:
                ax.set_xlim(zoom["xmin"], zoom["xmax"])
        elif zoom:
            if zoom.get("xmin") is not None and zoom.get("xmax") is not None:
                ax.set_xlim(zoom["xmin"], zoom["xmax"])
            if zoom.get("ymin") is not None and zoom.get("ymax") is not None:
                ax.set_ylim(zoom["ymin"], zoom["ymax"])
            if (equal_axes and is_rhi and not time_range) or (
                    not is_rhi and not is_vpt and not time_range):
                # A PPI is a map, so a kilometre east has to stay the same
                # length as a kilometre north however the box was dragged.
                # "box" shrinks the panel to the window's shape, so the
                # window drawn is exactly the window asked for. The
                # alternative, "datalim", keeps the panel size and rewrites
                # the limits - which crops the dragged region rather than
                # padding it. get_position() reports the shrunken box, so
                # the pixel mapping published below still holds.
                ax.set_aspect("equal", adjustable="box")

        # Last, because the overlay reads the limits to decide how much
        # coastline to fetch, and a zoom may just have changed them. Only on
        # PPIs: an RHI's axes are range against height, where a coast has no
        # meaning.
        if basemap != "off" and not is_rhi and not is_vpt and not ray_view:
            try:
                _overlay_basemap(
                    ax,
                    float(np.asarray(sweep_radar.latitude["data"]).ravel()[0]),
                    float(np.asarray(sweep_radar.longitude["data"]).ravel()[0]),
                    basemap, theme,
                )
            except Exception:                       # noqa: BLE001
                # A missing or broken coastline must never cost the panel the
                # data it was asked to show.
                pass

        ax.grid(True, alpha=0.25, linestyle=":")

    for ax in flat_axes[n:]:
        ax.set_axis_off()

    angle_twin = None
    if angle_ax is not None:
        try:
            angle_twin = _plot_angles(angle_ax, sweep_radar)
            if ray_window is not None:
                # The selection drawn back onto the strip it was dragged
                # on, so what the panels above are showing is visible
                # rather than remembered. Behind the traces, and faint:
                # it marks the interval without hiding the angles in it.
                angle_ax.axvspan(ray_window[0], ray_window[1],
                                 color=_RAY_WINDOW_COLOUR, alpha=0.22,
                                 zorder=0, linewidth=0)
                for edge in ray_window[:2]:
                    angle_ax.axvline(edge, color=_RAY_WINDOW_COLOUR,
                                     alpha=0.75, linewidth=1.0, zorder=0)
            # Only a time-range view shares the strip's x axis with the
            # panels above, so only there does a zoom of theirs apply to
            # it. In a scan view the panels are in kilometres and the
            # window would crop the trace to an unrelated interval.
            if time_range and zoom and zoom.get("xmin") is not None:
                angle_ax.set_xlim(zoom["xmin"], zoom["xmax"])
        except Exception as exc:                    # noqa: BLE001
            angle_ax.text(0.5, 0.5, f"antenna angles unavailable:\n{exc}",
                          ha="center", va="center",
                          transform=angle_ax.transAxes,
                          fontsize=9, color="crimson")
            angle_ax.set_axis_off()

    heading = f"{Path(path).name}"
    if whole_file:
        # The angle of a file that holds twenty azimuths is not a fact about
        # the figure, so say how many sweeps are in it instead.
        count = int(sweep_radar.nsweeps or 1)
        if count > 1:
            angle = f"{count} sweeps"
    if ray_view:
        # The ray's own angle, and the companion angle that fixes the plane
        # it was swept in, so the heading says exactly which beam this is.
        companion = ("azimuth" if ray_axis == "elevation" else "elevation")
        other = np.asarray(
            (render_radar.azimuth if companion == "azimuth"
             else render_radar.elevation)["data"], dtype=float
        ).ravel()
        # Numbered within the set it was picked from, which is the whole
        # sweep unless a time window has narrowed it, so the index cannot
        # be read against the wrong total.
        angle = (f"ray {ray_index} of {other.size}"
                 f" | {ray_axis} {ray_at:.3f}\u00b0"
                 f" | {companion} {float(other[ray_index]):.3f}\u00b0")
    selected = (f"{ray_window[2]} of {ray_window[3]} rays"
                if ray_window is not None else None)
    subheading = " | ".join(
        part for part in (title_time, kind.upper() or None, selected,
                          "time-range" if time_range else None,
                          "ray" if ray_view else None, angle) if part
    )
    fig.suptitle(
        f"{heading}\n{subheading}", fontsize=11, y=0.995,
        family="monospace",
    )
    is_map = not is_rhi and not is_vpt and not time_range and not ray_view
    settle_key = layout_key
    if is_map:
        # A map panel is sized to its window by the equal aspect ratio, so
        # two volumes that differ only in the sector they swept need
        # layouts of their own. Only here: an RHI or a time-range view is
        # laid out without regard to its limits, and putting those in the
        # key would give every scan of a series - each running for its own
        # number of seconds - a fresh layout, and the jitter back with it.
        settle_key = layout_key + tuple(
            (*ax.get_xlim(), *ax.get_ylim()) for ax in flat_axes[:n]
        )

    with _angle_labels_standardised(angle_ax, angle_twin):
        reused = _settle_layout(fig, settle_key, rect=(0, 0, 1, 0.97))
    if not reused:
        if is_map:
            _align_colorbars(fig, flat_axes[:n])
        if angle_ax is not None:
            # After both of the above, which are what finally settle where
            # the data panels sit.
            _align_angle_axis(fig, flat_axes[:n], angle_ax, angle_twin)
        _store_layout(fig, settle_key)
    elif is_map:
        # The boxes are already right, but a PPI's limits are not: under an
        # equal aspect ratio they are settled against the box, and nothing
        # has done that yet for this figure. The geometry published below
        # has to be the limits actually drawn.
        for ax in flat_axes[:n]:
            ax.apply_aspect()

    buffer = io.BytesIO()
    # No bbox_inches="tight" here: cropping would make the saved image a
    # different size from figsize*dpi, and the axes positions recorded below
    # would no longer map onto the pixels the browser receives. tight_layout
    # already removes most of the slack.
    fig.savefig(buffer, format="png", dpi=dpi,
                facecolor=fig.get_facecolor())

    width_px = int(round(figsize[0] * dpi))
    height_px = int(round(figsize[1] * dpi))
    panels = []
    for ax, name in zip(flat_axes, present):
        box = ax.get_position()          # figure fractions, origin bottom-left
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        panels.append({
            "field": name,
            # Pixel box with origin top-left, which is what the browser uses.
            "x0": box.x0 * width_px,
            "x1": box.x1 * width_px,
            "y0": (1.0 - box.y1) * height_px,
            "y1": (1.0 - box.y0) * height_px,
            "xmin": float(xlim[0]), "xmax": float(xlim[1]),
            "ymin": float(ylim[0]), "ymax": float(ylim[1]),
        })

    meta = {
        "width": width_px,
        "height": height_px,
        "scan_type": kind,
        "view": view,
        # The angle strip is deliberately absent from "panels": it is not a
        # field panel, and a drag across it must not be read as a zoom
        # window in degrees and then applied to panels measured in
        # kilometres.
        "angles": bool(angle_ax is not None),
        "panels": panels,
        # The strip's own box and x axis, in seconds from the first ray of
        # the sweep. Kept out of "panels" for the reason given above - a
        # drag here is not a zoom in kilometres - but published, because a
        # drag here *is* a ray selection and the browser needs the mapping
        # to turn pixels into seconds.
        "angle_panel": _angle_panel_geometry(angle_ax, width_px, height_px),
        # Where the drawn ray sits in the sweep, and how far the sweep
        # runs either side of it. Ray playback steps the angle by a fixed
        # number of degrees and needs the span to know when to wrap; a
        # sweep may hold 65 rays or 700 over the same few degrees, so the
        # count alone would not tell it.
        "ray": _ray_position(render_radar, is_rhi, ray_index, ray_at,
                             ray_axis) if ray_view else None,
        "x_label": ("Range (km)" if ray_view else
                    "Time (UTC)" if time_range else
                    "Time" if is_vpt else
                    "Distance from radar (km)" if is_rhi else "East-West (km)"),
        "y_label": ("" if ray_view else
                    "Range (km)" if time_range else
                    "Height (km)" if (is_rhi or is_vpt)
                    else "North-South (km)"),
    }
    # Drop the figure's contents before returning. The arrays behind a big
    # file are reachable from the axes until this happens, and the caller
    # has no handle on the figure to do it itself.
    fig.clear()
    return buffer.getvalue(), meta


#: A break in the time axis is drawn where consecutive rays are further
#: apart than this multiple of the record's median ray spacing. Between the
#: sweeps of a volume the antenna has to return to the start of the next
#: one, which on a WOEST RHI volume is several seconds against a ray every
#: 0.1 s - painting that as one enormously wide column of gates would state
#: that the radar saw something there for those seconds, and it did not.
_TIME_GAP_FACTOR = 3.0


def _cell_edges(centres: np.ndarray, fallback_width: float = 1.0) -> np.ndarray:
    """Cell boundaries around a row of coordinates, for ``pcolormesh``.

    ``shading="flat"`` wants one more boundary than it has values. Taking
    the midpoints keeps each cell centred on the ray or gate it belongs to,
    so a feature reads at the time and range it was actually measured at;
    the outermost half-cells are mirrored from their neighbours.
    """
    values = np.asarray(centres, dtype=float).ravel()
    if values.size == 0:
        return np.zeros(0)
    if values.size == 1:
        half = abs(float(fallback_width)) / 2.0 or 0.5
        return np.array([values[0] - half, values[0] + half])
    middle = 0.5 * (values[:-1] + values[1:])
    return np.concatenate((
        [values[0] - (middle[0] - values[0])],
        middle,
        [values[-1] + (values[-1] - middle[-1])],
    ))


def _time_segments(seconds: np.ndarray,
                   gap_factor: float = _TIME_GAP_FACTOR) -> list:
    """Ray index ranges that are contiguous in time, as ``(start, stop)``.

    Each is drawn as its own mesh, which leaves the gaps between them blank
    rather than stretched across, and costs nothing when there are none:
    the whole record comes back as a single range. The slices are views on
    the field array, so no part of it is copied to plot it in pieces.
    """
    values = np.asarray(seconds, dtype=float).ravel()
    if values.size < 2:
        return [(0, int(values.size))]

    steps = np.diff(values)
    forward = steps[steps > 0]
    median = float(np.median(forward)) if forward.size else 0.0
    if median <= 0:
        return [(0, int(values.size))]

    # Rays that go backwards in time break the record too: a mesh whose x
    # coordinates are not increasing is drawn folded over itself.
    breaks = np.nonzero((steps > gap_factor * median) | (steps <= 0))[0]
    if not breaks.size:
        return [(0, int(values.size))]

    bounds = [0] + [int(i) + 1 for i in breaks] + [int(values.size)]
    return [(a, b) for a, b in zip(bounds[:-1], bounds[1:]) if b > a]


#: Below this span, in seconds, a time axis is labelled to hundredths.
#: Chosen against the tick spacing matplotlib picks rather than the span
#: itself: with six or so ticks across the axis, anything shorter than this
#: puts more than one of them inside a second, where a bare HH:MM:SS prints
#: the same label twice. Above it the decimals are all ".00" and say
#: nothing - which is how a 17-second PPI came to be labelled to the
#: hundredth.
_SUBSECOND_SPAN = 10.0


def _clock_formatter(radar, ax):
    """Tick formatter turning seconds-from-first-ray into a UTC clock time.

    The axis itself carries elapsed seconds rather than matplotlib dates,
    because the zoom window the page round-trips through the URL is rounded
    to three decimals - which on a date number is a resolution of about a
    minute and a half, far coarser than the records being looked at.

    The precision is taken from the axis limits at the moment the ticks are
    drawn, not from the data: it has to follow a zoom, and one decided per
    tick instead would label the same axis ``09:04:45.60`` and ``09:04:46``
    alternately, as though the two were measured differently.
    """
    try:
        import pyart

        start = pyart.graph.common.generate_radar_time_begin(radar)
    except Exception:                               # noqa: BLE001
        start = None

    def format_tick(value, _position=None):
        if start is None:
            return f"{value:g}"
        moment = start + datetime.timedelta(seconds=float(value))
        low, high = ax.get_xlim()
        if abs(high - low) < _SUBSECOND_SPAN:
            return moment.strftime("%H:%M:%S.%f")[:-4]
        return moment.strftime("%H:%M:%S")

    return FuncFormatter(format_tick)


def _plot_time_range(fig, ax, radar, name: str, vmin: float, vmax: float,
                     cmap: str, gatefilter, colorbar_label: str,
                     max_range_km: Optional[float], title: str) -> None:
    """Draw one field as time against range, rather than in scan geometry.

    Every ray the radar collected, in the order it collected them, with the
    gates up the y axis. Py-ART has no display for this - ``plot_vpt`` is
    the nearest, and it assumes a vertically pointing beam so it converts
    range to height - so the mesh is built here.
    """
    field = radar.fields.get(name, {})
    data = field.get("data")
    if data is None:
        raise RenderError(f"{name} holds no data")

    excluded = getattr(gatefilter, "gate_excluded", None) if gatefilter else None
    if excluded is not None and np.any(excluded):
        # copy=False: these arrays run to hundreds of megabytes, and the
        # mask can be attached without duplicating the values behind it.
        data = np.ma.masked_where(excluded, data, copy=False)

    times = np.asarray(radar.time["data"], dtype=float).ravel()
    ranges = np.asarray(radar.range["data"], dtype=float).ravel() / 1000.0
    if times.size == 0 or ranges.size == 0:
        raise RenderError("no rays to draw")

    # Relative to the first ray drawn, so the number in a shared zoom URL
    # means the same thing on any frame of the series; the ticks are
    # labelled with the absolute UTC time by _clock_formatter.
    elapsed = times - times[0]
    y_edges = _cell_edges(ranges)

    mesh = None
    x_lo, x_hi = None, None
    for start, stop in _time_segments(elapsed):
        block = elapsed[start:stop]
        x_edges = _cell_edges(block, fallback_width=1.0)
        mesh = ax.pcolormesh(
            x_edges, y_edges, np.ma.asarray(data[start:stop]).T,
            vmin=vmin, vmax=vmax, cmap=cmap, shading="flat",
        )
        x_lo = x_edges[0] if x_lo is None else min(x_lo, x_edges[0])
        x_hi = x_edges[-1] if x_hi is None else max(x_hi, x_edges[-1])

    if mesh is None:
        raise RenderError("no rays to draw")

    fig.colorbar(mesh, ax=ax, label=colorbar_label)
    ax.set_title(title)
    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Range (km)")
    ax.xaxis.set_major_formatter(_clock_formatter(radar, ax))
    if x_lo is not None and x_hi > x_lo:
        ax.set_xlim(float(x_lo), float(x_hi))
    ax.set_ylim(0.0, float(max_range_km) if max_range_km
                else float(y_edges[-1]))


def _ray_position(render_radar, is_rhi: bool, index, angle, axis) -> Optional[dict]:
    """The drawn ray's place in the sweep, for the browser to step along."""
    if index is None:
        return None
    angles, _axis = _ray_angles(render_radar, is_rhi)
    if angles.size == 0:
        return None
    return {
        "index": int(index),
        "angle": float(angle),
        "axis": axis,
        "count": int(angles.size),
        "min": float(np.nanmin(angles)),
        "max": float(np.nanmax(angles)),
    }


def _angle_panel_geometry(angle_ax, width_px: int, height_px: int):
    """The angle strip's pixel box and time axis, or ``None`` if it is off.

    Same shape as an entry in ``panels`` so the browser can reuse its
    pixel mapping, but ``xmin``/``xmax`` are seconds from the first ray of
    the sweep rather than kilometres.
    """
    if angle_ax is None:
        return None
    box = angle_ax.get_position()
    xlim = angle_ax.get_xlim()
    return {
        "x0": box.x0 * width_px,
        "x1": box.x1 * width_px,
        "y0": (1.0 - box.y1) * height_px,
        "y1": (1.0 - box.y0) * height_px,
        "xmin": float(xlim[0]), "xmax": float(xlim[1]),
    }


def _rays_in_time_window(radar, base: float, t_from: float, t_to: float):
    """``radar`` holding only the rays collected in ``[t_from, t_to]``.

    The window is in seconds from ``base``, which is the time of the first
    ray of the *whole* sweep - the same origin the angle strip's x axis
    uses, so a window dragged across that strip means here what it looked
    like there. Passing the base in rather than taking ``time[0]`` matters
    because the rays may already have been reversed by
    :func:`_rays_in_angle_order`, which would otherwise put the origin at
    the end of the sweep.

    Built the way the reversal is: a shallow copy with only the per-ray
    dictionaries rebound. A deepcopy would duplicate every field, and
    these files run to hundreds of megabytes.
    """
    times = np.asarray(radar.time["data"], dtype=float).ravel() - base
    keep = (times >= t_from) & (times <= t_to)
    nkept = int(keep.sum())
    if nkept == 0:
        raise RenderError(
            "no rays were collected in the selected interval "
            f"({t_from:.1f} to {t_to:.1f} s)"
        )
    nrays = times.shape[0]
    if nkept == nrays:
        return radar, nkept, nrays

    subset = copy.copy(radar)

    def masked_block(block):
        data = block.get("data")
        if data is None or np.shape(data)[:1] != (nrays,):
            return block
        picked = dict(block)
        picked["data"] = data[keep]
        return picked

    for attr in ("azimuth", "elevation", "time", "scan_rate",
                 "antenna_transition"):
        block = getattr(subset, attr, None)
        if isinstance(block, dict):
            setattr(subset, attr, masked_block(block))
    subset.fields = {name: masked_block(block)
                     for name, block in radar.fields.items()}
    # Py-ART reads nrays and the sweep index off these, and a mesh built
    # from a radar whose header still claims the full count draws rays that
    # are no longer there.
    subset.nrays = nkept
    if isinstance(getattr(subset, "sweep_start_ray_index", None), dict):
        subset.sweep_start_ray_index = dict(
            subset.sweep_start_ray_index, data=np.array([0]))
    if isinstance(getattr(subset, "sweep_end_ray_index", None), dict):
        subset.sweep_end_ray_index = dict(
            subset.sweep_end_ray_index, data=np.array([nkept - 1]))
    return subset, nkept, nrays


def _ground_height_to_antenna(ground_m, height_m) -> tuple:
    """``(elevation_deg, slant_range_m)`` for a point in an RHI panel.

    The exact inverse of :func:`pyart.core.antenna_to_cartesian`, whose
    forward form under the 4/3 earth model is::

        z = sqrt(r^2 + R^2 + 2 r R sin(el)) - R
        s = R arcsin(r cos(el) / (R + z))

    Writing ``u = r cos(el)`` and ``v = r sin(el)``, the second equation
    gives ``u`` outright and the first becomes a quadratic in ``v``, so
    both come back in closed form with no iteration.

    Py-ART ships ``cartesian_to_antenna``, but it is *not* this inverse -
    it omits the refraction term, and on a CAMRa RHI it returns an
    elevation about 0.1 degrees high. Rays there are 0.02 degrees apart,
    so that is five rays of error, and a click would not select the ray
    it was pointing at. This agrees with the forward transform to within
    1e-6 degrees.
    """
    R = _EFFECTIVE_EARTH_RADIUS_M
    z = np.asarray(height_m, dtype=float)
    u = (R + z) * np.sin(np.asarray(ground_m, dtype=float) / R)
    # The positive root: the gate is in front of the antenna, not behind.
    v = -R + np.sqrt(np.maximum(R * R - u * u + z * z + 2.0 * z * R, 0.0))
    return np.degrees(np.arctan2(v, u)), np.hypot(u, v)


def _ray_angles(sweep_radar, is_rhi: bool) -> tuple:
    """``(angles_deg, axis)`` for the axis the dish was driving."""
    if is_rhi:
        angles = np.asarray(sweep_radar.elevation["data"], dtype=float).ravel()
        return angles, "elevation"
    angles = np.asarray(sweep_radar.azimuth["data"], dtype=float).ravel() % 360.0
    return angles, "azimuth"


def _nearest_ray(angles, target: float, is_rhi: bool) -> int:
    """Index of the ray closest to ``target`` degrees."""
    if is_rhi:
        offsets = np.abs(angles - float(target))
    else:
        # Shortest way round the circle, so a target just east of north
        # does not pick a ray 359 degrees away.
        offsets = np.abs((angles - float(target) + 180.0) % 360.0 - 180.0)
    return int(np.argmin(offsets))


def _pick_ray(sweep_radar, is_rhi: bool, x_km: float, y_km: float,
              angle: Optional[float] = None) -> tuple:
    """The ray nearest a clicked point, or nearest ``angle`` if given.

    Returns ``(index, angle_deg, axis)``. The angle returned is the ray's
    own, not the one asked for: the plot is always a ray the radar
    actually collected, never an interpolation between two of them.

    The angle path is what ray playback steps along. Addressing a ray by
    angle rather than by index is what lets the step be a fixed number of
    degrees across sweeps that hold anything from 65 rays to 700, and what
    keeps a shared link pointing at the same beam rather than at whatever
    is nth in some other file.
    """
    if angle is not None:
        angles, axis = _ray_angles(sweep_radar, is_rhi)
        if angles.size == 0:
            raise RenderError("this sweep holds no rays")
        index = _nearest_ray(angles, angle, is_rhi)
        return index, float(angles[index]), axis

    if is_rhi:
        # plot_rhi's x axis is ground range, signed by which side of the
        # radar the ray is on, and its y axis is height above the radar.
        elevation, _slant = _ground_height_to_antenna(
            abs(float(x_km)) * 1000.0, float(y_km) * 1000.0
        )
        target = float(np.asarray(elevation).ravel()[0])
        angles = np.asarray(sweep_radar.elevation["data"], dtype=float).ravel()
        offsets = np.abs(angles - target)
        axis = "elevation"
    else:
        # A PPI's axes are the ground projection, which preserves azimuth
        # exactly, so no earth model is involved. Note the argument order:
        # azimuth is measured clockwise from north, x is east and y north.
        target = float(np.degrees(np.arctan2(float(x_km), float(y_km))) % 360.0)
        angles = np.asarray(sweep_radar.azimuth["data"], dtype=float).ravel() % 360.0
        # Shortest way round the circle, so a click just east of north does
        # not pick a ray 359 degrees away.
        offsets = np.abs((angles - target + 180.0) % 360.0 - 180.0)
        axis = "azimuth"

    if angles.size == 0:
        raise RenderError("this sweep holds no rays")
    index = int(np.argmin(offsets))
    return index, float(angles[index]), axis


def _plot_ray(ax, radar, name: str, ray_index: int, vmin: float, vmax: float,
              cmap: str, gatefilter, label: str, units: str,
              max_range_km: Optional[float], last: bool) -> None:
    """Draw one ray's gates as a line against range."""
    field = radar.fields.get(name, {})
    data = field.get("data")
    if data is None:
        raise RenderError(f"{name} holds no data")
    values = np.ma.asarray(data[ray_index])

    excluded = getattr(gatefilter, "gate_excluded", None) if gatefilter else None
    if excluded is not None:
        values = np.ma.masked_where(excluded[ray_index], values)

    ranges = np.asarray(radar.range["data"], dtype=float).ravel() / 1000.0

    # Taken from the field's own colour map rather than from a cycle, so a
    # trace keeps the colour its mesh panel is drawn in and the two read as
    # the same field. 0.65 rather than the end: the extremes of most of
    # these maps are near-white or near-black and vanish against the axes.
    try:
        colour = matplotlib.colormaps[cmap](0.65)
    except Exception:                               # noqa: BLE001
        colour = "#1f77b4"

    ax.plot(ranges, values, lw=0.9, color=colour)
    ax.set_ylabel(f"{label}\n({units})" if units else label, fontsize=9)
    ax.set_xlim(0.0, float(max_range_km) if max_range_km
                else float(ranges[-1] if ranges.size else 1.0))
    # The colour scale's limits, not the trace's own range: every frame of a
    # series is then drawn on the same axis, so stepping the time slider
    # shows the profile changing rather than the axis rescaling under it.
    if vmin is not None and vmax is not None and vmax > vmin:
        ax.set_ylim(vmin, vmax)
    if last:
        ax.set_xlabel("Range (km)")
    else:
        # One shared range axis at the foot of the stack; the panels above
        # keep their ticks but lose the repeated labels.
        ax.tick_params(labelbottom=False)


#: Height in inches of the antenna-angle strip, added to the figure when it
#: is asked for. Enough for two traces and a clock axis, and no more: it is
#: there to be read against the panels above, not to compete with them.
_ANGLE_ROW_IN = 2.3

#: Colours of the two traces. Fixed rather than taken from the style cycle,
#: because azimuth and elevation have to keep the same colour between the
#: light and dark themes - the axis labels are coloured to match, and that
#: is what identifies which trace is which in place of a legend box.
_AZIMUTH_COLOUR = "#1f77b4"
_ELEVATION_COLOUR = "#e8710a"

#: The selected-interval shading on the angle strip. Deliberately neither
#: of the trace colours: it marks a region, not a third quantity.
_RAY_WINDOW_COLOUR = "#3a7d3a"


def _break_at_wrap(degrees: np.ndarray, jump: float = 180.0) -> np.ndarray:
    """Angles with a NaN inserted wherever they wrap, so a line plot breaks.

    A surveillance PPI passes through 360/0 once a revolution. Joined up,
    that is a vertical stroke the full height of the panel, and on a volume
    of them the trace is more stroke than scan.
    """
    values = np.asarray(degrees, dtype=float).ravel().copy()
    if values.size < 2:
        return values
    wraps = np.nonzero(np.abs(np.diff(values)) > jump)[0]
    if wraps.size:
        # The NaN replaces the last point before the wrap rather than being
        # inserted beside it, which keeps the array the same length as the
        # time axis it is drawn against.
        values[wraps] = np.nan
    return values


#: Narrowest span, in degrees, either angle axis is given. A parked
#: antenna wanders by a thousandth of a degree, and autoscaled to that the
#: trace is a mountain range with an axis reading 90.0000 to 90.0020 - a
#: picture of the encoder's last digit, presented as if it were the scan.
_ANGLE_MIN_SPAN = 1.0


def _scale_angle_axis(ax, values) -> None:
    """Limits for one angle trace: padded, and never absurdly magnified."""
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if not finite.size:
        return
    low, high = float(finite.min()), float(finite.max())
    if high - low < _ANGLE_MIN_SPAN:
        middle = 0.5 * (low + high)
        low, high = (middle - _ANGLE_MIN_SPAN / 2.0,
                     middle + _ANGLE_MIN_SPAN / 2.0)
    else:
        pad = 0.05 * (high - low)
        low, high = low - pad, high + pad
    ax.set_ylim(low, high)
    # No "+9e1" offset above the ticks: these are angles, and the reader
    # wants to see 270, not 0.002 and a note.
    ax.ticklabel_format(axis="y", style="plain", useOffset=False)


def _plot_angles(ax, radar):
    """Trace where the antenna was pointing, against time.

    Azimuth and elevation share the strip on separate scales: a sector PPI
    moves 20 degrees in azimuth where elevation does not move at all, and
    one pair of limits covering both would flatten whichever is the point
    of the scan. The y labels carry the colours instead of a legend, so
    nothing covers the traces.

    Drawn for exactly the rays the panels above are drawn from - one sweep,
    or the whole file in the whole-file view - so the strip describes the
    figure it sits under rather than the file in general.

    Returns the twinned elevation axes, which has to be moved along with
    the strip when the strip is repositioned.
    """
    times = np.asarray(radar.time["data"], dtype=float).ravel()
    azimuth = np.asarray(radar.azimuth["data"], dtype=float).ravel()
    elevation = np.asarray(radar.elevation["data"], dtype=float).ravel()
    if times.size == 0:
        raise RenderError("this file records no ray times")

    elapsed = times - times[0]
    elevation_ax = ax.twinx()

    # Same segmentation as the time-range mesh: a line drawn straight
    # across a gap in the record asserts the antenna moved steadily through
    # it, which is exactly what the reader is looking at this strip to find
    # out.
    for start, stop in _time_segments(elapsed):
        span = elapsed[start:stop]
        ax.plot(span, _break_at_wrap(azimuth[start:stop]),
                color=_AZIMUTH_COLOUR, linewidth=1.3)
        # Dashed, because the two scales are independent: a parked antenna
        # puts both traces dead centre of their own axis, and two solid
        # lines in that position are one line with the lower of them
        # invisible under the other.
        elevation_ax.plot(span, elevation[start:stop],
                          color=_ELEVATION_COLOUR, linewidth=1.3,
                          linestyle="--")

    _scale_angle_axis(ax, azimuth)
    _scale_angle_axis(elevation_ax, elevation)
    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Azimuth (°)", color=_AZIMUTH_COLOUR)
    ax.tick_params(axis="y", colors=_AZIMUTH_COLOUR)
    elevation_ax.set_ylabel("Elevation (°)", color=_ELEVATION_COLOUR)
    elevation_ax.tick_params(axis="y", colors=_ELEVATION_COLOUR)
    ax.xaxis.set_major_formatter(_clock_formatter(radar, ax))
    if elapsed.size > 1 and elapsed[-1] > elapsed[0]:
        ax.set_xlim(float(elapsed[0]), float(elapsed[-1]))
        # Few enough clock labels to fit side by side: they are eight
        # characters each, and the strip is only as wide as the panels
        # above it.
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
    ax.grid(True, alpha=0.25, linestyle=":")
    return elevation_ax


#: Stand-ins measured in place of the angle strip's tick labels while the
#: figure is laid out. Wide enough for any bearing or clock time, and the
#: same width whatever the scan did.
_ANGLE_LABEL_STANDIN = "888.8"
_CLOCK_LABEL_STANDIN = "88:88:88"


@contextlib.contextmanager
def _angle_labels_standardised(angle_ax, twin=None):
    """Lay the figure out as if the strip's labels were always the same.

    They have no business varying it. ``tight_layout`` sizes the columns
    to fit what it can see, and what it sees at the edges of the strip
    depends on the scan: an elevation that barely moved is labelled
    "-0.25" to "1.00" where one that climbed through a volume is labelled
    "0.0" to "2.0", and a clock label reaches into the margin by however
    much of it hangs past the first tick. Two more characters there narrow
    the column, and an equal-aspect panel that is narrower is also
    shorter - so the plot changes size according to how far the dish
    happened to tilt.

    Measuring a stand-in of fixed width instead reserves the same margin
    every time. It is deliberately a little wider than a real label rather
    than nothing at all: hiding them outright measures a margin too narrow
    to draw them in, and the strip's own axis labels end up clipped.
    """
    swapped, limits = [], []
    for axes, standin in ((angle_ax, _ANGLE_LABEL_STANDIN),
                          (twin, _ANGLE_LABEL_STANDIN),
                          (angle_ax, _CLOCK_LABEL_STANDIN)):
        if axes is None:
            continue
        clock = standin is _CLOCK_LABEL_STANDIN
        axis = axes.xaxis if clock else axes.yaxis
        swapped.append((axis, axis.get_major_formatter()))
        # A formatter and not the label text, which the tick machinery
        # regenerates from the formatter the moment anything is measured.
        axis.set_major_formatter(FuncFormatter(
            lambda value, position, text=standin: text))
        # And a canonical range, which puts a tick hard against each end
        # of the axis. Where the end ticks fall is the other half of this:
        # a label is drawn centred on its tick, so one at the very edge
        # hangs half outside the frame and one a little inside does not.
        # Restored before anything is drawn, so the scale the reader sees
        # is still the scan's own.
        get_lim, set_lim = ((axes.get_xlim, axes.set_xlim) if clock
                            else (axes.get_ylim, axes.set_ylim))
        limits.append((set_lim, get_lim()))
        set_lim(0.0, 1.0)
    try:
        yield
    finally:
        for axis, formatter in swapped:
            axis.set_major_formatter(formatter)
        for set_lim, bounds in limits:
            set_lim(*bounds)


def _align_angle_axis(fig, data_axes, angle_ax, twin=None) -> None:
    """Make the angle strip span exactly the data panels' plot area.

    The panels give width to their colorbars and the strip has none, so
    left alone it runs wider than they do and the time under a feature in
    the mesh is not the time above the same place in the trace. In a scan
    view there is nothing to line up with, but matching the width still
    keeps the figure from looking like two unrelated plots stacked.
    """
    boxes = [ax.get_position() for ax in data_axes if ax.get_visible()]
    if not boxes:
        return
    left = min(box.x0 for box in boxes)
    right = max(box.x1 for box in boxes)
    if right <= left:
        return
    own = angle_ax.get_position()
    box = [left, own.y0, right - left, own.height]
    angle_ax.set_position(box)
    # The elevation scale is a separate axes sharing the same box, and it
    # does not follow of its own accord: left behind, its right-hand ticks
    # would stand away from the strip they belong to.
    if twin is not None:
        twin.set_position(box)


#: Geometry settled once and then held: where the axes of a figure of a
#: given shape sit, and what window each of its panels shows. Bounded
#: because the keys include the zoom window, so a user dragging around a
#: scan would otherwise grow it without end.
_LAYOUT_CACHE: dict = {}
_LAYOUT_CACHE_LOCK = threading.Lock()
_LAYOUT_CACHE_MAX = 2048


def _layout_signature(fig) -> tuple:
    """What this figure is made of, as opposed to where its parts sit.

    Part of the cache key rather than something checked against it, so that
    a figure which lost a panel to a failed render - and with it that
    panel's colorbar - gets its own entry instead of either taking or
    overwriting the layout of a whole one.
    """
    return tuple(ax.get_label() or "" for ax in fig.axes)


def _settled_file(key) -> Path:
    """Where settled geometry is kept between runs.

    Beside the figure cache, and carrying the same renderer revision,
    because the two have to agree: a series played back from a cache
    written before a restart would otherwise mix frames settled by the old
    process with frames settled by the new one, and the jitter this exists
    to remove would be back.
    """
    digest = _cache_key(settled="|".join(repr(part) for part in key),
                        rev=_RENDERER_REVISION)
    directory = Path(RENDER_CACHE) / "_layouts"
    directory.mkdir(parents=True, exist_ok=True)
    return directory / f"{digest}.json"


def _recall(key):
    """The geometry settled for ``key``, from memory or from disk."""
    with _LAYOUT_CACHE_LOCK:
        if key in _LAYOUT_CACHE:
            return _LAYOUT_CACHE[key]
    try:
        with open(_settled_file(key)) as handle:
            value = json.load(handle)
    except (OSError, ValueError):
        return None
    with _LAYOUT_CACHE_LOCK:
        _LAYOUT_CACHE[key] = value
    return value


def _remember(key, value) -> None:
    with _LAYOUT_CACHE_LOCK:
        if len(_LAYOUT_CACHE) >= _LAYOUT_CACHE_MAX:
            _LAYOUT_CACHE.clear()
        _LAYOUT_CACHE[key] = value
    path = _settled_file(key)
    try:
        # Written under a name of this thread's own and moved into place:
        # two threads settling the same shape at once must not leave half a
        # file behind for a third to read.
        scratch = path.with_suffix(f".{os.getpid()}-{threading.get_ident()}")
        with open(scratch, "w") as handle:
            json.dump(value, handle)
        os.replace(scratch, path)
    except OSError:
        pass


#: Sector edges are rounded out to a whole number of these degrees. The
#: point is to be coarse against the jitter it absorbs - a few tenths of a
#: degree - while staying fine enough that a sector scan is not framed as
#: if it were a quarter of the sky.
_SECTOR_STEP_DEG = 5.0

#: A sweep with no gap wider than this in azimuth went all the way round.
_SECTOR_CLOSED_DEG = 15.0


def _azimuth_sector(azimuth) -> Optional[tuple]:
    """The arc a sweep covered, as (start, end) bearings with start <= end.

    Found from the widest gap between neighbouring rays rather than from
    the smallest and largest azimuth, which say nothing useful about a
    sector running through north: its rays sit at both 0.1 and 359.9
    degrees, and the extremes would call it a full circle.

    None if the sweep went all the way round, or holds too few rays to say.
    """
    rays = np.asarray(azimuth, dtype=float).ravel() % 360.0
    rays = np.sort(rays[np.isfinite(rays)])
    if rays.size < 3:
        return None
    gaps = np.diff(np.concatenate([rays, rays[:1] + 360.0]))
    widest = int(np.argmax(gaps))
    if gaps[widest] < _SECTOR_CLOSED_DEG:
        return None
    start = float(rays[(widest + 1) % rays.size])
    end = float(rays[widest])
    if end < start:
        end += 360.0
    return (start, end)


def _nominal_window(sweep_radar, is_rhi: bool, current: tuple):
    """The window a scan of this shape should be drawn in.

    Autoscaling frames a scan on the rays it happens to hold, and that
    moves from one scan of a volume to the next: a sector ends wherever
    the antenna was when the last dwell closed, a tenth of a degree either
    way, and the ground range shortens as the elevation rises. Everything
    placed in data coordinates - the gridlines, the coastline, the radar
    at the origin - then slides from frame to frame.

    So the window is computed instead from what the scan was asked to do:
    its full slant range, and its sector rounded out to whole steps. Two
    scans of a volume give the same answer - and, unlike remembering what
    the first scan of a series happened to use, so do two processes that
    never speak to each other, which is what a pre-render fanned out
    across a job array is.

    ``current`` is the autoscaled window, consulted only for what cannot
    jitter: which side of the radar an RHI was pointing.
    """
    try:
        ranges = np.asarray(sweep_radar.range["data"], dtype=float).ravel()
    except (AttributeError, KeyError, TypeError, ValueError):
        return None
    if ranges.size < 2:
        return None
    # Half a gate beyond the last gate centre, which is where the mesh ends.
    radius = float(ranges[-1] + 0.5 * (ranges[-1] - ranges[-2])) / 1000.0
    if not math.isfinite(radius) or radius <= 0:
        return None

    if is_rhi:
        # The height axis is already fixed by the caller; only the range
        # axis is in question, and it runs from the radar to the end of
        # the rays - backwards too, for an RHI drawn through the zenith.
        x0 = -radius if current[0] < -0.01 * radius else 0.0
        return [x0, radius, current[2], current[3]]

    try:
        sector = _azimuth_sector(sweep_radar.azimuth["data"])
    except (AttributeError, KeyError, TypeError, ValueError):
        sector = None
    if sector is None:
        return [-radius, radius, -radius, radius]

    start = math.floor(sector[0] / _SECTOR_STEP_DEG) * _SECTOR_STEP_DEG
    end = math.ceil(sector[1] / _SECTOR_STEP_DEG) * _SECTOR_STEP_DEG
    # A sector reaches furthest at its own two edges, at whichever cardinal
    # bearings lie between them, and - since every sector starts at the
    # radar - at the origin.
    bearings = [start, end] + [b for b in range(0, 721, 90) if start < b < end]
    xs = [0.0] + [radius * math.sin(math.radians(b)) for b in bearings]
    ys = [0.0] + [radius * math.cos(math.radians(b)) for b in bearings]
    return [min(xs), max(xs), min(ys), max(ys)]


def _hold_window(ax, sweep_radar, is_rhi: bool = False) -> None:
    """Draw this panel in its nominal window rather than an autoscaled one."""
    current = (*ax.get_xlim(), *ax.get_ylim())
    if not all(math.isfinite(value) for value in current):
        return
    window = _nominal_window(sweep_radar, is_rhi, current)
    if window is None or window[1] <= window[0] or window[3] <= window[2]:
        return
    ax.set_xlim(window[0], window[1])
    ax.set_ylim(window[2], window[3])


def _settle_layout(fig, key, rect=(0, 0, 1, 0.97)) -> bool:
    """Lay the figure out, reusing the layout settled for the same shape.

    ``tight_layout`` measures what is really drawn, and some of that moves
    with the data. A tick label sits wherever its tick falls, so an axis
    whose lowest tick lands hard against the frame hangs further below it
    than one whose lowest tick sits a little inside - a few pixels, which
    are then shared out among the rows, leaving the panel above a slightly
    different size. On a single figure that is invisible; played through as
    a series it reads as the plot breathing.

    So the first figure of a given shape is laid out by measurement and its
    boxes kept, and every later figure of that shape is given those boxes
    instead of being measured again. The key carries everything that ought
    to change a layout - figure size, grid, which fields, whether there is
    an angle strip, the zoom window - so what this suppresses is only the
    jitter.

    Returns True if a cached layout was applied, in which case the caller
    should skip the alignment passes too: their results are already in the
    boxes just restored, and re-running them would measure the data again.
    """
    boxes = _recall(("layout",) + key + (_layout_signature(fig),))
    if boxes is not None and len(boxes) == len(fig.axes):
        for ax, bounds in zip(fig.axes, boxes):
            ax.set_position(list(bounds))
        return True
    fig.tight_layout(rect=rect)
    return False


def _store_layout(fig, key) -> None:
    """Keep this figure's finished boxes for the next one of its shape.

    Called after the alignment passes rather than straight after
    ``tight_layout``, because those are what finally decide where things
    sit, and it is the finished positions a later figure needs.
    """
    full_key = ("layout",) + key + (_layout_signature(fig),)
    if _recall(full_key) is None:
        _remember(full_key, [list(ax.get_position().bounds)
                             for ax in fig.axes])


#: Measured from a rendered 2x2 PPI at the default figure size: the plot area
#: of a panel is this wide in inches, and a row costs this much more than the
#: plot area for its title, tick labels and axis label. Both are independent
#: of the column count, because the figure width grows with it.
_PPI_PANEL_WIDTH_IN = 5.34
_PPI_ROW_OVERHEAD_IN = 1.32


def _ppi_zoom_height(zoom: dict, nrows: int) -> float:
    """Figure height that fits a zoomed PPI without a band of empty space.

    A PPI keeps an equal aspect ratio, so a panel showing a wide, shallow
    window is itself wide and shallow. Left at the default height the panels
    would shrink inside tall slots and the figure would be mostly gap.
    """
    # A window may name one axis only - a ray plot zooms along range
    # alone - and the shape of the panel cannot be worked out from half a
    # box, so fall back to the unzoomed height.
    if any(zoom.get(k) is None for k in ("xmin", "xmax", "ymin", "ymax")):
        return 6.4 * nrows
    width = zoom["xmax"] - zoom["xmin"]
    height = zoom["ymax"] - zoom["ymin"]
    if width <= 0 or height <= 0:
        return 6.4 * nrows
    plot_height = _PPI_PANEL_WIDTH_IN / (width / height)
    row = min(max(plot_height + _PPI_ROW_OVERHEAD_IN, 2.4), 9.0)
    return row * nrows + 0.4          # 0.4 in for the figure's own title


def _align_colorbars(fig, axes) -> None:
    """Make each colorbar the height of the panel it belongs to.

    A PPI holds an equal aspect ratio, so matplotlib shrinks the panel to
    the shape of the window being shown. The colorbar does not follow: it
    was sized from the panel's slot before that happened, and is left
    standing taller than the plot beside it. Zooming makes this glaring,
    because a tall or wide window shrinks the panel a long way.

    ``apply_aspect`` is what performs that shrink, normally during the
    draw. Calling it here settles the geometry early, so the colorbars can
    be matched to it and the panel boxes reported to the browser are the
    ones actually drawn. It is idempotent - it works from the axes'
    original position - so the draw repeating it changes nothing.
    """
    for ax in axes:
        ax.apply_aspect()
        box = ax.get_position()
        for mappable in list(ax.collections) + list(ax.images):
            bar = getattr(mappable, "colorbar", None)
            if bar is None:
                continue
            cbox = bar.ax.get_position()
            bar.ax.set_position([cbox.x0, box.y0, cbox.width, box.height])


def _decode_cf_string(raw) -> str:
    """Read one CfRadial short string.

    These are stored as fixed-width arrays of single characters, padded with
    a mask rather than with spaces, so a sweep mode arrives as 32 separate
    one-byte elements rather than as ``b"manual_rhi"``. Stringifying that
    array gives its repr, in which none of the words are contiguous -- which
    silently defeats any attempt to match on it.
    """
    if isinstance(raw, bytes):
        text = raw.decode("utf-8", "ignore")
    elif isinstance(raw, str):
        text = raw
    else:
        try:
            parts = []
            for char in np.ma.filled(np.ma.asarray(raw), b""):
                parts.append(char.decode("utf-8", "ignore")
                             if isinstance(char, bytes) else str(char))
            text = "".join(parts)
        except Exception:                       # noqa: BLE001
            text = ""
    return text.replace("\x00", "").strip()


def _sweep_kind(sweep_radar, scan_type: str) -> str:
    """Geometry of the sweep being drawn: ``rhi``, ``vpt`` or ``ppi``.

    CfRadial records a ``sweep_mode`` per sweep, and that is the
    authoritative answer -- more so than the filename, which describes the
    file as a whole and is simply wrong for a volume of mixed sweeps. The
    filename is kept as the fallback for files that omit the mode or write
    something unrecognised in it.
    """
    try:
        mode = _decode_cf_string(sweep_radar.sweep_mode["data"][0]).lower()
    except Exception:                           # noqa: BLE001
        mode = ""

    if mode:
        if "rhi" in mode:
            return "srhi" if "sector" in mode else "rhi"
        if "vertical" in mode or "pointing" in mode or mode == "idle":
            return "vpt"
        if "ppi" in mode or "surveillance" in mode or "sector" in mode:
            return "ppi"
    return (scan_type or "").lower()


def _title_time(radar) -> str:
    try:
        import pyart

        return pyart.graph.common.generate_radar_time_begin(radar).strftime(
            "%Y-%m-%d %H:%M:%SZ"
        )
    except Exception:  # noqa: BLE001
        return ""


def _sweep_angle(radar, is_rhi: bool) -> str:
    """The angle in the figure's title, derived the same way as the readout.

    Both go through :func:`_derive_angle` so the number under the slider and
    the number over the plot are always the same number.
    """
    try:
        axis = "az" if is_rhi else "el"
        angle = _derive_angle(np.asarray(radar.azimuth["data"]).ravel(),
                              np.asarray(radar.elevation["data"]).ravel(),
                              axis)
        return f"{axis} {angle:.2f}°"
    except Exception:  # noqa: BLE001
        return ""
