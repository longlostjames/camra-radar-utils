"""Read-side queries against the index.

Every function takes an open :class:`sqlite3.Connection` and returns plain
dicts/lists, so templates never see sqlite3 row objects.
"""

from __future__ import annotations

import os.path
import sqlite3
from typing import Any, Optional

from .naming import format_date, format_time


def _rows(cursor) -> list:
    return [dict(row) for row in cursor.fetchall()]


def _source_clause(source: Optional[str], prefix: str = "") -> tuple:
    """SQL fragment and parameters restricting a query to one holding.

    The same campaign name appears in more than one source - WOEST is both a
    working tree on the GWS and an archived release under ``/badc/ncas-cao``
    - and those are different files, differently processed. So every query
    that names a campaign has to name a source too, or the two holdings merge
    into one listing with duplicate-looking timestamps.

    ``source=None`` means "do not filter", which is only right for whole-index
    views such as the source picker's own counts.
    """
    if not source:
        return "", []
    return f"{prefix}source = ?", [source]


def _with_source(where: list, params: list, source: Optional[str],
                 prefix: str = "") -> None:
    clause, values = _source_clause(source, prefix)
    if clause:
        where.append(clause)
        params.extend(values)


# --------------------------------------------------------------------------
# Campaign level
# --------------------------------------------------------------------------

def campaign_instrument_names(conn: sqlite3.Connection, campaign: str,
                              source: Optional[str] = None) -> list:
    """Instrument names the campaign's files actually carry.

    Reported from the filenames rather than from the campaign YAML,
    because the published name depends on who ran the instrument when
    each scan was taken -- cfarr-, ncas- or stfc-radar-camra-1 for CAMRa
    -- and the YAML holds one entry for the whole campaign.  Reading it
    off the data states what is there instead of inferring it, and stays
    right through the next handover with nobody editing anything.

    Grouped by version, which is the cheap way to get a representative
    path without scanning every row: the name cannot vary within a
    version, since one run of the processing produces all of them.
    """
    where = ["campaign = ?", "kind = 'data'"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    rows = conn.execute(
        f"""
        SELECT version, MIN(path) AS sample, COUNT(*) AS n
        FROM files WHERE {' AND '.join(where)}
        GROUP BY version
        """,
        params,
    ).fetchall()

    found: dict = {}
    for row in rows:
        # <instrument>_<location>_<date>-<time>_... is the convention, so
        # the instrument is everything before the first underscore.
        stem = os.path.basename(row["sample"] or "")
        name = stem.split("_", 1)[0]
        if not name:
            continue
        if not row["version"]:
            # Legacy raw containers, radar-camra_<stamp>_<scan>.nc, which
            # carry no version and are not published products: their stem
            # is a container convention, not an instrument name.
            continue
        entry = found.setdefault(name, {"name": name, "versions": [], "n_files": 0})
        entry["versions"].append(row["version"])
        entry["n_files"] += row["n"] or 0
    for entry in found.values():
        entry["versions"] = sorted(set(entry["versions"]))
    return sorted(found.values(), key=lambda e: e["name"])


def source_campaigns(conn: sqlite3.Connection, source: str) -> list:
    """Campaign directories that actually hold data in one source.

    The GWS tree's campaigns are declared in config, but the archive's are
    whatever the archive happens to contain, so they have to be read back out
    of the index rather than assumed.
    """
    return _rows(conn.execute(
        """
        SELECT campaign,
               COUNT(*) FILTER (WHERE kind='data' AND superseded=0) AS n_data,
               MIN(date) FILTER (WHERE kind='data' AND superseded=0 AND date<>'')
                                                                    AS first_date,
               MAX(date) FILTER (WHERE kind='data' AND superseded=0 AND date<>'')
                                                                    AS last_date
        FROM files WHERE source = ? AND campaign <> ''
        GROUP BY campaign
        HAVING n_data > 0
        ORDER BY campaign
        """,
        (source,),
    ))


def source_counts(conn: sqlite3.Connection) -> dict:
    """Data-file count per source, for the picker. Zero means "not indexed"."""
    return {
        r["source"]: r["n"]
        for r in _rows(conn.execute(
            "SELECT source, COUNT(*) AS n FROM files "
            "WHERE kind='data' AND superseded=0 GROUP BY source"
        ))
    }


def campaign_summary(conn: sqlite3.Connection, campaign: str,
                     source: Optional[str] = None) -> dict:
    """Totals and date span for one campaign."""
    where = ["campaign = ?"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    row = conn.execute(
        f"""
        SELECT
            COUNT(*) FILTER (WHERE kind='data' AND superseded=0)      AS n_data,
            COUNT(*) FILTER (WHERE kind='quicklook' AND superseded=0) AS n_quicklook,
            COUNT(*) FILTER (WHERE superseded=1)                      AS n_superseded,
            MIN(date) FILTER (WHERE kind='data' AND superseded=0)     AS first_date,
            MAX(date) FILTER (WHERE kind='data' AND superseded=0)     AS last_date,
            COUNT(DISTINCT date) FILTER (WHERE kind='data' AND superseded=0)
                                                                      AS n_days,
            SUM(size_bytes) FILTER (WHERE kind='data' AND superseded=0)
                                                                      AS bytes_data
        FROM files WHERE {' AND '.join(where)}
        """,
        params,
    ).fetchone()
    summary = dict(row) if row else {}
    summary["first_date_fmt"] = format_date(summary.get("first_date") or "")
    summary["last_date_fmt"] = format_date(summary.get("last_date") or "")
    summary["scan_types"] = scan_type_counts(conn, campaign, source)
    summary["levels"] = level_counts(conn, campaign, source)
    return summary


def scan_type_counts(conn: sqlite3.Connection, campaign: str,
                     source: Optional[str] = None) -> list:
    where = ["campaign=?", "kind='data'", "superseded=0", "scan_type<>''"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    return _rows(conn.execute(
        f"SELECT scan_type, COUNT(*) AS n FROM files "
        f"WHERE {' AND '.join(where)} "
        f"GROUP BY scan_type ORDER BY n DESC",
        params,
    ))


def level_counts(conn: sqlite3.Connection, campaign: str,
                 source: Optional[str] = None) -> list:
    where = ["campaign=?", "kind='data'", "superseded=0", "level<>''"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    return _rows(conn.execute(
        f"SELECT level, COUNT(*) AS n FROM files "
        f"WHERE {' AND '.join(where)} "
        f"GROUP BY level ORDER BY level",
        params,
    ))


def campaign_days(conn: sqlite3.Connection, campaign: str,
                  source: Optional[str] = None) -> list:
    """One row per day with data, for the calendar view."""
    where = ["campaign=?", "superseded=0", "date<>''"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    rows = _rows(conn.execute(
        f"""
        SELECT
            date,
            COUNT(*) FILTER (WHERE kind='data')      AS n_data,
            COUNT(*) FILTER (WHERE kind='quicklook') AS n_quicklook,
            GROUP_CONCAT(DISTINCT scan_type)         AS scan_types,
            GROUP_CONCAT(DISTINCT period)            AS periods,
            SUM(size_bytes) FILTER (WHERE kind='data') AS bytes_data
        FROM files
        WHERE {' AND '.join(where)}
        GROUP BY date
        HAVING n_data > 0 OR n_quicklook > 0
        ORDER BY date
        """,
        params,
    ))
    for row in rows:
        row["date_fmt"] = format_date(row["date"])
        row["scan_types"] = sorted(
            t for t in (row["scan_types"] or "").split(",") if t
        )
        row["periods"] = sorted(
            p for p in (row["periods"] or "").split(",") if p
        )
    return rows


#: Asks for the files that sit in no variant subdirectory at all, which the
#: empty string cannot do because that is also "no filter".  Used as the form
#: value of the "main" choice in the variant pickers.
NO_VARIANT = "__none__"


def _with_variant(where: list, params: list, variant: Optional[str],
                  prefix: str = "") -> None:
    """Add a variant clause, treating NO_VARIANT as 'not in a subdirectory'."""
    if not variant:
        return
    if variant == NO_VARIANT:
        where.append(f"{prefix}variant = ''")
    else:
        where.append(f"{prefix}variant = ?")
        params.append(variant)


def campaign_variants_available(conn: sqlite3.Connection,
                                campaign: Optional[str] = None,
                                source: Optional[str] = None,
                                date: Optional[str] = None) -> list:
    """Distinct variant subdirectories holding data files.

    A variant is a subdirectory that is not part of the campaign/level/date
    layout -- a reprocessing kept beside the main tree, such as WOEST's
    ``L1_v1.0.2``, or a scratch copy such as ``keep``.  Only returned when
    something is actually filed under one, so the picker stays hidden for the
    campaigns and days that have none.
    """
    where = ["kind='data'", "variant<>''"]
    params: list[Any] = []
    if campaign:
        where.append("campaign=?")
        params.append(campaign)
    if date:
        where.append("date=?")
        params.append(date)
    _with_source(where, params, source)
    return [
        r["variant"] for r in _rows(conn.execute(
            f"SELECT DISTINCT variant FROM files "
            f"WHERE {' AND '.join(where)} ORDER BY variant",
            params,
        ))
    ]


def campaign_levels_available(conn: sqlite3.Connection, campaign: str,
                              source: Optional[str] = None) -> list:
    where = ["campaign=?", "level<>''"]
    params: list[Any] = [campaign]
    _with_source(where, params, source)
    return [
        r["level"] for r in _rows(conn.execute(
            f"SELECT DISTINCT level FROM files "
            f"WHERE {' AND '.join(where)} ORDER BY level",
            params,
        ))
    ]


# --------------------------------------------------------------------------
# Day level
# --------------------------------------------------------------------------

def day_scans(
    conn: sqlite3.Connection,
    campaign: str,
    date: str,
    level: Optional[str] = None,
    include_superseded: bool = False,
    source: Optional[str] = None,
    variant: Optional[str] = None,
) -> list:
    """Time-ordered scans for one day, with deep-scan detail where available."""
    where = ["f.campaign = ?", "f.date = ?", "f.kind = 'data'"]
    params: list[Any] = [campaign, date]
    _with_source(where, params, source, "f.")
    if not include_superseded:
        where.append("f.superseded = 0")
    if level:
        where.append("f.level = ?")
        params.append(level)
    _with_variant(where, params, variant, "f.")

    rows = _rows(conn.execute(
        f"""
        SELECT f.*, d.n_sweeps, d.n_rays, d.n_gates, d.range_max_km,
               d.fixed_angles, d.azimuth_min, d.azimuth_max,
               d.elevation_min, d.elevation_max, d.duration_s, d.fields,
               (SELECT COUNT(*) FROM files q
                 WHERE q.source = f.source AND q.campaign = f.campaign
                   AND q.kind = 'quicklook'
                   AND q.date = f.date AND q.time = f.time
                   AND q.superseded = 0)                      AS n_quicklooks
        FROM files f
        LEFT JOIN scan_detail d ON d.file_id = f.id
        WHERE {' AND '.join(where)}
        ORDER BY f.time, f.level, f.path
        """,
        params,
    ))
    for row in rows:
        _decorate_scan(row)
    return rows


def _decorate_scan(row: dict) -> None:
    row["time_fmt"] = format_time(row.get("time") or "")
    row["date_fmt"] = format_date(row.get("date") or "")
    row["field_list"] = [f for f in (row.get("fields") or "").split(",") if f]
    row["fixed_angle_list"] = [
        a for a in (row.get("fixed_angles") or "").split(",") if a
    ]
    size = row.get("size_bytes") or 0
    row["size_fmt"] = _format_bytes(size)


def _format_bytes(num: float) -> str:
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if abs(num) < 1024.0:
            return f"{num:.0f} {unit}" if unit == "B" else f"{num:.1f} {unit}"
        num /= 1024.0
    return f"{num:.1f} PB"


def day_quicklooks(
    conn: sqlite3.Connection,
    campaign: str,
    date: str,
    scan_type: Optional[str] = None,
    include_superseded: bool = False,
    source: Optional[str] = None,
) -> list:
    where = ["campaign = ?", "date = ?", "kind = 'quicklook'"]
    params: list[Any] = [campaign, date]
    _with_source(where, params, source)
    if not include_superseded:
        where.append("superseded = 0")
    if scan_type:
        where.append("scan_type = ?")
        params.append(scan_type)

    rows = _rows(conn.execute(
        f"SELECT * FROM files WHERE {' AND '.join(where)} "
        f"ORDER BY time, angle, path",
        params,
    ))
    for row in rows:
        row["time_fmt"] = format_time(row.get("time") or "")
    return rows


def quicklooks_for_scan(conn: sqlite3.Connection, scan: dict) -> list:
    """Quicklook images belonging to one data file, matched on timestamp."""
    rows = _rows(conn.execute(
        "SELECT * FROM files WHERE source=? AND campaign=? "
        "AND kind='quicklook' "
        "AND date=? AND time=? AND superseded=0 ORDER BY angle, sweep, path",
        (scan.get("source"), scan["campaign"], scan["date"], scan["time"]),
    ))
    for row in rows:
        row["time_fmt"] = format_time(row.get("time") or "")
    return rows


# --------------------------------------------------------------------------
# Single file
# --------------------------------------------------------------------------

def get_file(conn: sqlite3.Connection, file_id: int) -> Optional[dict]:
    row = conn.execute(
        "SELECT f.*, d.n_sweeps, d.n_rays, d.n_gates, d.range_max_km, "
        "       d.fixed_angles, d.azimuth_min, d.azimuth_max, "
        "       d.elevation_min, d.elevation_max, d.duration_s, d.fields, "
        "       d.scan_name, d.time_start, d.time_end, d.error AS detail_error "
        "FROM files f LEFT JOIN scan_detail d ON d.file_id = f.id "
        "WHERE f.id = ?",
        (file_id,),
    ).fetchone()
    if row is None:
        return None
    scan = dict(row)
    _decorate_scan(scan)
    return scan


def get_file_by_path(conn: sqlite3.Connection, path: str) -> Optional[dict]:
    row = conn.execute("SELECT id FROM files WHERE path = ?", (path,)).fetchone()
    return get_file(conn, row["id"]) if row else None


#: Columns that together identify one comparable time series of scans: the
#: same kind of scan, processed the same way, on one day. Stepping through a
#: series therefore only ever changes the time.
#:
#: stream, scan_variant and version are part of the key because without them
#: ~2,200 timestamps in the tree are ambiguous (CCREST-M keeps ``ts``
#: time-series copies beside the ordinary files, and WOEST holds v1.0.0 and
#: v1.0.1 of the same sweep in one directory). With them, 3 ambiguous
#: timestamps remain out of 20,481 data files.
#:
#: source is part of the key for the same reason: WOEST exists both as the
#: working tree on the GWS and as an archived release under /badc/ncas-cao,
#: and a slider that stepped between the two would present them as one run.
SERIES_KEY = (
    "source", "campaign", "date", "scan_type", "scan_variant", "level",
    "period", "variant", "stream", "version",
)


def scan_series(conn: sqlite3.Connection, scan: dict) -> dict:
    """The ordered set of scans that the given scan belongs to.

    Returns the time-ordered list plus the position of ``scan`` within it, so
    the scan page can offer a time slider that steps through scans of the same
    type and processing level on that day.
    """
    clauses = ["kind = 'data'", "superseded = 0"]
    params: list[Any] = []
    for column in SERIES_KEY:
        # IS rather than = so NULL/empty key parts match each other.
        clauses.append(f"{column} IS ?")
        params.append(scan.get(column))

    rows = _rows(conn.execute(
        f"SELECT id, time FROM files WHERE {' AND '.join(clauses)} "
        f"ORDER BY time, id",
        params,
    ))
    for row in rows:
        row["time_fmt"] = format_time(row.get("time") or "")

    position = next(
        (i for i, row in enumerate(rows) if row["id"] == scan["id"]), -1
    )
    return {"frames": rows, "position": position, "count": len(rows)}


# --------------------------------------------------------------------------
# Search
# --------------------------------------------------------------------------

def search_scans(
    conn: sqlite3.Connection,
    source: Optional[str] = None,
    campaign: Optional[str] = None,
    scan_type: Optional[str] = None,
    level: Optional[str] = None,
    period: Optional[str] = None,
    variant: Optional[str] = None,
    date_from: Optional[str] = None,
    date_to: Optional[str] = None,
    time_from: Optional[str] = None,
    time_to: Optional[str] = None,
    elev_min: Optional[float] = None,
    elev_max: Optional[float] = None,
    azim_min: Optional[float] = None,
    azim_max: Optional[float] = None,
    field_name: Optional[str] = None,
    include_superseded: bool = False,
    limit: int = 500,
    offset: int = 0,
) -> dict:
    """Filter data files by geometry and metadata.

    Geometry filters use deep-scan values where present and fall back to the
    angle encoded in a matching quicklook filename, so they still work for
    files that have not been deep-scanned.
    """
    where = ["f.kind = 'data'"]
    params: list[Any] = []

    def add(clause: str, *values) -> None:
        where.append(clause)
        params.extend(values)

    if source:
        add("f.source = ?", source)
    if campaign:
        add("f.campaign = ?", campaign)
    if scan_type:
        add("f.scan_type = ?", scan_type)
    if level:
        add("f.level = ?", level)
    if period:
        add("f.period = ?", period)
    _with_variant(where, params, variant, "f.")
    if not include_superseded:
        add("f.superseded = 0")
    if date_from:
        add("f.date >= ?", date_from)
    if date_to:
        add("f.date <= ?", date_to)
    if time_from:
        add("f.time >= ?", time_from)
    if time_to:
        add("f.time <= ?", time_to)
    if field_name:
        add("d.fields LIKE ?", f"%{field_name}%")

    # Elevation: deep-scan range overlap, else quicklook "el" angle.
    if elev_min is not None:
        add("(COALESCE(d.elevation_max, ql.angle) >= ?)", elev_min)
    if elev_max is not None:
        add("(COALESCE(d.elevation_min, ql.angle) <= ?)", elev_max)
    if azim_min is not None:
        add("(COALESCE(d.azimuth_max, ql.angle) >= ?)", azim_min)
    if azim_max is not None:
        add("(COALESCE(d.azimuth_min, ql.angle) <= ?)", azim_max)

    # One representative quicklook angle per data file.
    join = """
        LEFT JOIN scan_detail d ON d.file_id = f.id
        LEFT JOIN (
            SELECT source, campaign, date, time, AVG(angle) AS angle
            FROM files WHERE kind='quicklook' AND angle IS NOT NULL
            GROUP BY source, campaign, date, time
        ) ql ON ql.source = f.source AND ql.campaign = f.campaign
                AND ql.date = f.date AND ql.time = f.time
    """
    clause = " AND ".join(where)

    total = conn.execute(
        f"SELECT COUNT(*) AS n FROM files f {join} WHERE {clause}", params
    ).fetchone()["n"]

    rows = _rows(conn.execute(
        f"""
        SELECT f.*, d.n_sweeps, d.n_rays, d.range_max_km, d.fixed_angles,
               d.azimuth_min, d.azimuth_max, d.elevation_min, d.elevation_max,
               d.duration_s, d.fields, ql.angle AS quicklook_angle
        FROM files f {join}
        WHERE {clause}
        ORDER BY f.date, f.time
        LIMIT ? OFFSET ?
        """,
        (*params, limit, offset),
    ))
    for row in rows:
        _decorate_scan(row)
    return {"total": total, "rows": rows, "limit": limit, "offset": offset}


def distinct_values(conn: sqlite3.Connection, column: str,
                    campaign: Optional[str] = None,
                    source: Optional[str] = None) -> list:
    """Distinct non-empty values of an indexed column, for filter dropdowns."""
    allowed = {"scan_type", "level", "period", "campaign", "region", "version",
               "source", "variant"}
    if column not in allowed:
        raise ValueError(f"column not allowed: {column}")
    sql = f"SELECT DISTINCT {column} AS v FROM files WHERE {column} <> ''"
    params: list[Any] = []
    if campaign:
        sql += " AND campaign = ?"
        params.append(campaign)
    if source:
        sql += " AND source = ?"
        params.append(source)
    sql += f" ORDER BY {column}"
    return [r["v"] for r in _rows(conn.execute(sql, params))]


def index_stats(conn: sqlite3.Connection,
                source: Optional[str] = None) -> dict:
    where, params = _source_clause(source)
    clause = f" WHERE {where}" if where else ""
    row = conn.execute(
        "SELECT COUNT(*) AS n_files, "
        "       COUNT(*) FILTER (WHERE kind='data') AS n_data, "
        "       COUNT(*) FILTER (WHERE kind='quicklook') AS n_quicklook "
        f"FROM files{clause}",
        params,
    ).fetchone()
    if source:
        deep = conn.execute(
            "SELECT COUNT(*) AS n FROM scan_detail d "
            "JOIN files f ON f.id = d.file_id WHERE f.source = ?",
            params,
        ).fetchone()
    else:
        deep = conn.execute("SELECT COUNT(*) AS n FROM scan_detail").fetchone()
    stats = dict(row)
    stats["n_deep"] = deep["n"]
    return stats
