"""SQLite index over the processed-data tree.

The index is built in two passes:

``build_index``
    Fast. Walks the filesystem and parses filenames only. Takes seconds.

``deep_scan``
    Slow and optional. Opens each NetCDF file to record sweep geometry, ray
    counts and available fields. Roughly 70 ms per file, so ~20 minutes for the
    full tree. It is incremental: files already scanned (and unchanged, by
    mtime) are skipped, so it can be interrupted and resumed.
"""

from __future__ import annotations

import sqlite3
import sys
from contextlib import closing
from pathlib import Path
from typing import Iterable, Iterator, Optional

from .config import CAMPAIGNS, DATA_ROOT, INDEX_DB, SOURCES
from .scanner import FileRecord, scan_campaign, scan_source

SCHEMA = """
CREATE TABLE IF NOT EXISTS files (
    id            INTEGER PRIMARY KEY,
    path          TEXT UNIQUE NOT NULL,
    source        TEXT NOT NULL DEFAULT 'gws',
    campaign      TEXT NOT NULL,
    kind          TEXT NOT NULL,
    level         TEXT,
    file_level    TEXT,
    period        TEXT,
    region        TEXT,
    stream        TEXT,
    variant       TEXT,
    date          TEXT,
    time          TEXT,
    datetime_iso  TEXT,
    scan_type     TEXT,
    scan_variant  TEXT,
    version       TEXT,
    angle_kind    TEXT,
    angle         REAL,
    qc_threshold  INTEGER,
    sweep         INTEGER,
    layout        TEXT,
    extras        TEXT,
    quicklook_set TEXT,
    superseded    INTEGER DEFAULT 0,
    size_bytes    INTEGER,
    mtime         REAL
);

-- Per-file sweep geometry, filled in by the optional deep scan.
CREATE TABLE IF NOT EXISTS scan_detail (
    file_id         INTEGER PRIMARY KEY REFERENCES files(id) ON DELETE CASCADE,
    mtime           REAL,
    n_sweeps        INTEGER,
    n_rays          INTEGER,
    n_gates         INTEGER,
    range_max_km    REAL,
    fixed_angles    TEXT,
    azimuth_min     REAL,
    azimuth_max     REAL,
    elevation_min   REAL,
    elevation_max   REAL,
    duration_s      REAL,
    time_start      TEXT,
    time_end        TEXT,
    fields          TEXT,
    scan_name       TEXT,
    error           TEXT
);

CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);
"""

#: Created after SCHEMA and after migrate_schema(), because
#: idx_files_source names a column that a database built before
#: multi-source support does not have until the migration adds it.
INDEXES = """
CREATE INDEX IF NOT EXISTS idx_files_campaign_date
    ON files (campaign, date, kind);
CREATE INDEX IF NOT EXISTS idx_files_source
    ON files (source, campaign, date, kind);
CREATE INDEX IF NOT EXISTS idx_files_lookup
    ON files (campaign, kind, superseded, date);
CREATE INDEX IF NOT EXISTS idx_files_scantype
    ON files (campaign, scan_type);
CREATE INDEX IF NOT EXISTS idx_files_datetime
    ON files (campaign, datetime_iso);
CREATE INDEX IF NOT EXISTS idx_files_angle
    ON files (campaign, angle_kind, angle);

"""

_FILE_COLUMNS = (
    "path", "source", "campaign", "kind", "level", "file_level", "period", "region", "stream",
    "variant", "date", "time", "datetime_iso", "scan_type", "scan_variant",
    "version", "angle_kind", "angle", "qc_threshold", "sweep", "layout",
    "extras", "quicklook_set", "superseded", "size_bytes", "mtime",
)


def connect(db_path: Path = INDEX_DB, read_only: bool = False) -> sqlite3.Connection:
    """Open the index database."""
    db_path = Path(db_path)
    if read_only and db_path.exists():
        conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    else:
        db_path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    return conn


def init_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(SCHEMA)
    migrate_schema(conn)
    conn.executescript(INDEXES)
    conn.commit()


def _record_row(record: FileRecord) -> tuple:
    return tuple(getattr(record, column) for column in _FILE_COLUMNS)


def migrate_schema(conn: sqlite3.Connection) -> None:
    """Bring an index built before a column existed up to date.

    ``CREATE TABLE IF NOT EXISTS`` does nothing to a table that is already
    there, so a database made before multi-source support has no ``source``
    column and every query naming it would fail.
    """
    have = {row["name"] for row in conn.execute("PRAGMA table_info(files)")}
    if "source" not in have:
        conn.execute(
            "ALTER TABLE files ADD COLUMN source TEXT NOT NULL DEFAULT 'gws'")
        conn.commit()


def _replace_rows(conn, where: str, args: tuple, records: list) -> None:
    """Swap the rows matching ``where`` for ``records``, keeping deep-scan detail.

    ``scan_detail`` is expensive to rebuild - twenty minutes for part of the
    tree - so it is re-attached by path rather than discarded with the rows
    that referenced it.
    """
    detail_cols = [
        "mtime", "n_sweeps", "n_rays", "n_gates", "range_max_km",
        "fixed_angles", "azimuth_min", "azimuth_max", "elevation_min",
        "elevation_max", "duration_s", "time_start", "time_end", "fields",
        "scan_name", "error",
    ]
    preserved = conn.execute(
        f"SELECT f.path, d.* FROM scan_detail d JOIN files f "
        f"ON f.id = d.file_id WHERE {where}", args
    ).fetchall()

    conn.execute(f"DELETE FROM files WHERE {where}", args)
    conn.executemany(
        f"INSERT OR REPLACE INTO files ({','.join(_FILE_COLUMNS)}) "
        f"VALUES ({','.join('?' * len(_FILE_COLUMNS))})",
        [_record_row(r) for r in records],
    )

    if preserved:
        path_to_id = dict(
            conn.execute(f"SELECT path, id FROM files WHERE {where}", args)
            .fetchall()
        )
        rows = []
        for row in preserved:
            new_id = path_to_id.get(row["path"])
            if new_id is not None:
                rows.append((new_id, *[row[c] for c in detail_cols]))
        if rows:
            conn.executemany(
                f"INSERT OR REPLACE INTO scan_detail "
                f"(file_id,{','.join(detail_cols)}) "
                f"VALUES ({','.join('?' * (len(detail_cols) + 1))})",
                rows,
            )


def build_index(
    db_path: Path = INDEX_DB,
    data_root: Path = DATA_ROOT,
    campaigns: Optional[Iterable[str]] = None,
    sources: Optional[Iterable[str]] = None,
    progress=None,
) -> dict:
    """Rebuild the fast file index. Returns per-source, per-campaign counts.

    The replacement unit is (source, campaign), not campaign: WOEST exists
    both on the group workspace and in the CEDA archive, so deleting by
    campaign alone would have each rebuild wipe the other holding's rows.
    """
    source_ids = list(sources) if sources else list(SOURCES)
    counts: dict = {}

    def tally(key, records):
        counts[key] = {
            "data": sum(1 for r in records if r.kind == "data"),
            "quicklook": sum(1 for r in records if r.kind == "quicklook"),
        }
        if progress:
            progress(f"  {key}: {counts[key]['data']} data, "
                     f"{counts[key]['quicklook']} quicklooks")

    with closing(connect(db_path)) as conn:
        init_schema(conn)

        for source in source_ids:
            spec = SOURCES.get(source)
            if spec is None:
                continue
            root = Path(spec["root"])
            if not root.is_dir():
                if progress:
                    progress(f"skipping {source}: {root} is not readable")
                continue

            if spec["layout"] == "campaign":
                for campaign in (list(campaigns) if campaigns
                                 else list(CAMPAIGNS)):
                    if progress:
                        progress(f"scanning {source}/{campaign} ...")
                    records = list(scan_campaign(campaign, root))
                    for record in records:
                        record.source = source
                    _replace_rows(conn, "source = ? AND campaign = ?",
                                  (source, campaign), records)
                    conn.commit()
                    tally(f"{source}/{campaign}", records)
            else:
                # One walk for the whole holding: these trees are not laid
                # out one directory per campaign.
                if progress:
                    progress(f"scanning {source} ...")
                records = list(scan_source(source))
                _replace_rows(conn, "source = ?", (source,), records)
                conn.commit()
                tally(source, records)

        conn.execute(
            "INSERT OR REPLACE INTO meta (key, value) "
            "VALUES ('data_root', ?)", (str(data_root),)
        )
        conn.commit()
    return counts


# --------------------------------------------------------------------------
# Deep scan
# --------------------------------------------------------------------------

def _read_netcdf_detail(path: str) -> dict:
    """Read sweep geometry from one NetCDF file. Never raises."""
    import numpy as np
    import netCDF4

    detail = {
        "n_sweeps": None, "n_rays": None, "n_gates": None,
        "range_max_km": None, "fixed_angles": None,
        "azimuth_min": None, "azimuth_max": None,
        "elevation_min": None, "elevation_max": None,
        "duration_s": None, "time_start": None, "time_end": None,
        "fields": None, "scan_name": None, "error": None,
    }
    try:
        with netCDF4.Dataset(path) as ds:
            dims = ds.dimensions
            detail["n_rays"] = len(dims["time"]) if "time" in dims else None
            detail["n_gates"] = len(dims["range"]) if "range" in dims else None
            detail["n_sweeps"] = len(dims["sweep"]) if "sweep" in dims else None
            detail["scan_name"] = getattr(ds, "scan_name", None)
            detail["time_start"] = getattr(ds, "time_coverage_start", None)
            detail["time_end"] = getattr(ds, "time_coverage_end", None)

            if "range" in ds.variables:
                rng = ds.variables["range"][:]
                if rng.size:
                    detail["range_max_km"] = float(np.max(rng)) / 1000.0

            if "fixed_angle" in ds.variables:
                angles = np.atleast_1d(ds.variables["fixed_angle"][:])
                detail["fixed_angles"] = ",".join(
                    f"{float(a):.2f}" for a in np.asarray(angles).ravel()
                )

            for name, lo, hi in (
                ("azimuth", "azimuth_min", "azimuth_max"),
                ("elevation", "elevation_min", "elevation_max"),
            ):
                if name in ds.variables:
                    values = np.asarray(ds.variables[name][:]).ravel()
                    if values.size:
                        detail[lo] = float(np.nanmin(values))
                        detail[hi] = float(np.nanmax(values))

            if "time" in ds.variables:
                times = np.asarray(ds.variables["time"][:]).ravel()
                if times.size > 1:
                    detail["duration_s"] = float(times[-1] - times[0])

            skip = {
                "time", "range", "azimuth", "elevation", "sweep_number",
                "fixed_angle", "sweep_start_ray_index", "sweep_end_ray_index",
                "sweep_mode", "prt", "pulse_width", "latitude", "longitude",
                "altitude", "altitude_agl", "time_coverage_start",
                "time_coverage_end", "time_reference", "volume_number",
                "radar_beam_width_h", "radar_beam_width_v", "frequency",
            }
            fields = [
                name for name, var in ds.variables.items()
                if name not in skip and var.ndim >= 2
            ]
            detail["fields"] = ",".join(sorted(fields))
    except Exception as exc:  # noqa: BLE001 - index must survive bad files
        detail["error"] = f"{type(exc).__name__}: {exc}"
    return detail


def deep_scan(
    db_path: Path = INDEX_DB,
    campaigns: Optional[Iterable[str]] = None,
    limit: Optional[int] = None,
    force: bool = False,
    sources: Optional[Iterable[str]] = None,
    progress=None,
) -> int:
    """Populate ``scan_detail`` for data files. Incremental and resumable.

    With no ``campaigns`` the scan covers every campaign in the index rather
    than the configured list, because the archives hold campaigns that were
    never declared in config - the Chilbolton archive is one continuous
    record under a single pseudo-campaign.
    """
    where = ["f.kind='data'"]
    params: list = []
    if campaigns:
        campaigns = list(campaigns)
        where.append(
            f"f.campaign IN ({','.join('?' * len(campaigns))})")
        params.extend(campaigns)
    if sources:
        sources = list(sources)
        where.append(f"f.source IN ({','.join('?' * len(sources))})")
        params.extend(sources)

    with closing(connect(db_path)) as conn:
        init_schema(conn)
        if force:
            query = (
                f"SELECT f.id, f.path, f.mtime FROM files f "
                f"WHERE {' AND '.join(where)} "
                f"ORDER BY f.campaign, f.date, f.time"
            )
        else:
            query = (
                f"SELECT f.id, f.path, f.mtime FROM files f "
                f"LEFT JOIN scan_detail d ON d.file_id = f.id "
                f"WHERE {' AND '.join(where)} "
                f"  AND (d.file_id IS NULL OR d.mtime IS NOT f.mtime) "
                f"ORDER BY f.campaign, f.date, f.time"
            )
        if limit:
            query += f" LIMIT {int(limit)}"

        todo = conn.execute(query, tuple(params)).fetchall()
        total = len(todo)
        if progress:
            progress(f"deep scan: {total} file(s) to read")

        done = 0
        batch = []
        for row in todo:
            detail = _read_netcdf_detail(row["path"])
            batch.append((
                row["id"], row["mtime"],
                detail["n_sweeps"], detail["n_rays"], detail["n_gates"],
                detail["range_max_km"], detail["fixed_angles"],
                detail["azimuth_min"], detail["azimuth_max"],
                detail["elevation_min"], detail["elevation_max"],
                detail["duration_s"], detail["time_start"], detail["time_end"],
                detail["fields"], detail["scan_name"], detail["error"],
            ))
            done += 1
            if len(batch) >= 200:
                _flush_detail(conn, batch)
                batch.clear()
                if progress:
                    progress(f"  {done}/{total}")
        if batch:
            _flush_detail(conn, batch)
        if progress:
            progress(f"deep scan complete: {done} file(s)")
    return done


def _flush_detail(conn: sqlite3.Connection, batch: list) -> None:
    conn.executemany(
        "INSERT OR REPLACE INTO scan_detail "
        "(file_id, mtime, n_sweeps, n_rays, n_gates, range_max_km, "
        " fixed_angles, azimuth_min, azimuth_max, elevation_min, "
        " elevation_max, duration_s, time_start, time_end, fields, "
        " scan_name, error) "
        "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        batch,
    )
    conn.commit()


def index_exists(db_path: Path = INDEX_DB) -> bool:
    path = Path(db_path)
    if not path.exists():
        return False
    try:
        with closing(connect(path, read_only=True)) as conn:
            conn.execute("SELECT 1 FROM files LIMIT 1").fetchone()
        return True
    except sqlite3.Error:
        return False
