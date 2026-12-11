"""Flask application for browsing and visualising CAMRa campaign data."""

from __future__ import annotations

import calendar
import datetime as dt
import sqlite3
from collections import defaultdict
from pathlib import Path

from flask import (
    Flask, Response, abort, g, jsonify, redirect, render_template, request,
    send_file, url_for,
)

from . import movie
from . import prerender
from . import queries as q
from .config import (
    CAMPAIGNS, DATA_ROOT, DEFAULT_FIELDS, DEFAULT_QC_THRESHOLD,
    DEFAULT_SOURCE, FIELD_STYLES, INDEX_DB, MOVIE_DIR, SOURCES,
    campaign_default_source,
    source_or_default,
)
from .index import connect, index_exists
from .metadata import (
    campaign_overview, flatten_percentages, load_campaign_metadata,
    load_instrument_metadata,
)
from .naming import format_date, format_time, scan_type_label
from .plotting import (
    BASEMAPS, VIEWS, RenderError, available_fields, basemap_available,
    render_geometry, render_sweep, cached_sweeps, resolve_sweep,
    sweep_inventory, would_refuse,
)


def create_app(config: dict | None = None) -> Flask:
    app = Flask(__name__)
    app.config.update(
        INDEX_DB=str(INDEX_DB),
        DATA_ROOT=str(DATA_ROOT),
        MOVIE_DIR=str(MOVIE_DIR),
        JSON_SORT_KEYS=False,
        # Without this, Flask caches templates whenever debug is off, so edits
        # to the HTML are silently ignored until the server is restarted.
        TEMPLATES_AUTO_RELOAD=True,
    )
    if config:
        app.config.update(config)

    # ---------------------------------------------------------------- db
    def get_db() -> sqlite3.Connection:
        if "db" not in g:
            g.db = connect(Path(app.config["INDEX_DB"]), read_only=True)
        return g.db

    @app.teardown_appcontext
    def close_db(_exception):
        db = g.pop("db", None)
        if db is not None:
            db.close()

    # ------------------------------------------------------- template env
    app.jinja_env.filters["fmtdate"] = format_date
    app.jinja_env.filters["fmttime"] = format_time
    app.jinja_env.filters["scanlabel"] = scan_type_label

    # ------------------------------------------------------------ source
    # Which holding the request is looking at. The GWS working tree, the
    # archived ncas-cao releases and the old Chilbolton archive hold
    # different data in different layouts, so a page shows one of them at a
    # time and every link carries the choice forward.
    def current_source() -> str:
        return getattr(g, "source", DEFAULT_SOURCE)

    @app.before_request
    def pick_source():
        # An explicit choice in the URL always wins. Without one, a
        # campaign may name the holding it should open on; before_request
        # runs after URL matching, so view_args already says which
        # campaign - if any - this request is for.
        requested = request.args.get("source", "")
        if requested:
            g.source = source_or_default(requested)
        else:
            campaign = (request.view_args or {}).get("campaign")
            g.source = campaign_default_source(campaign)

    @app.url_defaults
    def keep_source(endpoint, values):
        """Carry the chosen source into every URL the templates build.

        Doing it here rather than in the templates means a link added later
        cannot silently drop back to the GWS - which would look like the
        archive quietly losing files rather than like a missing parameter.
        """
        if endpoint == "static" or "source" in values:
            return
        # A file id already names a holding - the row says which - so these
        # routes resolve it themselves. Leaving them alone also keeps their
        # URLs free of a query string, which matters because the page builds
        # the render URLs by appending ".png?..." to them.
        if values.get("file_id") is not None:
            return
        source = current_source()
        if source != DEFAULT_SOURCE:
            values["source"] = source

    def source_campaigns(conn) -> dict:
        """Campaigns present in the current source, in display order.

        Config declares the GWS campaigns, but the archives hold whatever
        they hold, so the list is read back out of the index and only
        *ordered* by config.
        """
        present = {r["campaign"]: r
                   for r in q.source_campaigns(conn, current_source())}
        ordered = [c for c in CAMPAIGNS if c in present]
        ordered += sorted(c for c in present if c not in CAMPAIGNS)
        return {c: present[c] for c in ordered}

    @app.context_processor
    def inject_globals():
        conn = get_db() if index_exists(Path(app.config["INDEX_DB"])) else None
        names = list(source_campaigns(conn)) if conn else list(CAMPAIGNS)
        return {
            "campaigns": {c: CAMPAIGNS.get(c, {}) for c in names},
            "overviews": {c: campaign_overview(c) for c in names},
            "sources": SOURCES,
            "source": current_source(),
            "source_info": SOURCES[current_source()],
            "now": dt.datetime.now(),
        }

    @app.before_request
    def require_index():
        if request.endpoint in ("static", "no_index"):
            return None
        if not index_exists(Path(app.config["INDEX_DB"])):
            return redirect(url_for("no_index"))
        return None

    # ------------------------------------------------------------ routes
    @app.route("/no-index")
    def no_index():
        return render_template(
            "no_index.html",
            db_path=app.config["INDEX_DB"],
            data_root=app.config["DATA_ROOT"],
        ), 503

    @app.route("/")
    def home():
        conn = get_db()
        rows = []
        for campaign in source_campaigns(conn):
            summary = q.campaign_summary(conn, campaign, current_source())
            summary.update(campaign_overview(campaign))
            rows.append(summary)
        return render_template(
            "home.html",
            rows=rows,
            stats=q.index_stats(conn, current_source()),
            source_counts=q.source_counts(conn),
        )

    @app.route("/campaign/<campaign>")
    def campaign_view(campaign: str):
        conn = get_db()
        if campaign not in source_campaigns(conn):
            abort(404)
        days = q.campaign_days(conn, campaign, current_source())
        return render_template(
            "campaign.html",
            campaign=campaign,
            overview=campaign_overview(campaign),
            summary=q.campaign_summary(conn, campaign, current_source()),
            days=days,
            calendar_months=_build_calendar(days),
            max_scans=max((d["n_data"] for d in days), default=0),
        )

    @app.route("/campaign/<campaign>/metadata")
    def campaign_metadata(campaign: str):
        if campaign not in CAMPAIGNS:
            abort(404)
        meta = load_campaign_metadata(campaign)
        if not meta:
            abort(404, f"no metadata YAML for {campaign}")
        # Read off the data rather than inferred from the YAML: the
        # published instrument name depends on who ran the instrument when
        # each scan was taken, and the YAML has one entry for the campaign.
        published_names = q.campaign_instrument_names(
            get_db(), campaign, current_source())
        return render_template(
            "metadata.html",
            campaign=campaign,
            overview=campaign_overview(campaign),
            meta=meta,
            published_names=published_names,
            instruments_meta=load_instrument_metadata(),
            scientific_area=flatten_percentages(meta["scientific_area"]),
            research_area=flatten_percentages(meta["research_area"]),
            enri=flatten_percentages(meta["enri"]),
        )

    @app.route("/campaign/<campaign>/day/<date>")
    def day_view(campaign: str, date: str):
        conn = get_db()
        if campaign not in source_campaigns(conn):
            abort(404)
        source = current_source()
        level = request.args.get("level") or None
        variant = request.args.get("variant") or None
        scans = q.day_scans(conn, campaign, date, level=level, source=source,
                            variant=variant)
        quicklooks = q.day_quicklooks(conn, campaign, date, source=source)

        by_time = defaultdict(list)
        for image in quicklooks:
            by_time[image["time"]].append(image)
        for scan in scans:
            scan["quicklooks"] = by_time.get(scan["time"], [])

        days = [d["date"] for d in q.campaign_days(conn, campaign, source)]
        position = days.index(date) if date in days else -1

        return render_template(
            "day.html",
            campaign=campaign,
            overview=campaign_overview(campaign),
            date=date,
            scans=scans,
            quicklooks=quicklooks,
            levels=q.campaign_levels_available(conn, campaign, source),
            level=level,
            variants=q.campaign_variants_available(conn, campaign, source,
                                                   date=date),
            variant=variant,
            no_variant=q.NO_VARIANT,
            timeline=_build_timeline(scans),
            prev_day=days[position - 1] if position > 0 else None,
            next_day=(
                days[position + 1] if 0 <= position < len(days) - 1 else None
            ),
        )

    @app.route("/scan/<int:file_id>")
    def scan_view(file_id: int):
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan:
            abort(404)
        # A file id already names a holding, so trust the row over the query
        # string: following a link into the archive must not leave the
        # breadcrumbs pointing back at the GWS.
        g.source = source_or_default(scan.get("source") or "")

        requested = request.args.getlist("field")
        fields = requested or list(DEFAULT_FIELDS)
        sweep = request.args.get("sweep", type=int, default=0)
        qc = request.args.get("qc", type=int, default=DEFAULT_QC_THRESHOLD)
        basemap = request.args.get("map", "off")
        if basemap not in BASEMAPS:
            basemap = "off"
        view = request.args.get("view", "scan")
        if view not in VIEWS:
            view = "scan"
        angles = _flag(request.args, "angles")
        angle_order = _flag(request.args, "angleorder")
        equal_axes = _flag(request.args, "equalaxes")
        ray_x = request.args.get("rayx", type=float)
        ray_y = request.args.get("rayy", type=float)
        ray_from = request.args.get("rayfrom", type=float)
        ray_to = request.args.get("rayto", type=float)
        ray_angle = request.args.get("rayangle", type=float)

        file_fields = scan.get("field_list") or []
        exists = Path(scan["path"]).exists()
        if not file_fields and exists:
            try:
                file_fields = available_fields(scan["path"])
            except RenderError:
                file_fields = []

        # Straight from the header, so a multi-sweep volume is navigable
        # whether or not the campaign has been deep-scanned. Without this
        # the page guesses, and offers sweeps that do not exist.
        sweeps = (sweep_inventory(scan["path"]) if exists
                  else {"n_sweeps": 1, "angles": [], "modes": []})
        if sweep >= sweeps["n_sweeps"]:
            sweep = 0

        # Header-only check, so the page can offer the cluster rather than
        # just showing the refusal where this server cannot fit the render.
        too_large = bool(
            exists and fields
            and would_refuse(scan["path"], fields,
                             None if qc < 0 else qc, view=view)
        )

        return render_template(
            "scan.html",
            campaign=scan["campaign"],
            overview=campaign_overview(scan["campaign"]),
            scan=scan,
            quicklooks=q.quicklooks_for_scan(conn, scan),
            series=q.scan_series(conn, scan),
            file_fields=[f for f in file_fields if not f.startswith("QC_")],
            selected_fields=fields,
            sweep=sweep,
            qc=qc,
            # Carried through so a shared zoomed link renders zoomed on the
            # server, rather than flashing the full view and then narrowing.
            zoom=_zoom_window(request.args),
            field_styles=FIELD_STYLES,
            # Panels are laid out in this order whatever order the checkboxes
            # are ticked in, so the familiar DBZ/VEL/ZDR/LDR arrangement holds.
            field_order=list(FIELD_STYLES),
            too_large=too_large,
            sweeps=sweeps,
            exists=exists,
            basemap=basemap,
            basemap_available=basemap_available(),
            view=view,
            angles=angles,
            angle_order=angle_order,
            equal_axes=equal_axes,
            ray_x=ray_x,
            ray_y=ray_y,
            ray_from=ray_from,
            ray_to=ray_to,
            ray_angle=ray_angle,
        )

    @app.route("/render/<int:file_id>.png")
    def render_view(file_id: int):
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)

        params = _render_params(request.args)
        params["sweep"] = _locked_sweep(scan, params["sweep"],
                                        request.args)["sweep"]
        try:
            image = render_sweep(
                scan["path"], scan_type=scan["scan_type"], **params
            )
        except RenderError as exc:
            return _error_image(str(exc))
        response = Response(image, mimetype="image/png")
        # Frames are immutable for a given set of parameters, so let the
        # browser keep them; this is what makes a second playback pass smooth.
        response.headers["Cache-Control"] = "private, max-age=3600"
        return response

    #: Most frames a single angles.json call will open. A series that holds
    #: a multi-sweep volume is short in this archive - the WOEST RHI
    #: volumes come 8 to 24 a day - and the long series are single-sweep
    #: RHIs where no angle is ever locked. The cap is there so that a tree
    #: laid out differently degrades to the old behaviour rather than
    #: stalling on several hundred file opens.
    SERIES_ANGLE_LIMIT = 400

    @app.route("/series/<int:file_id>/angles.json")
    def series_angles(file_id: int):
        """Which frames of this series hold a sweep at the given angle.

        The page uses this to step along time through one azimuth only.
        Without it, a frame that has no such sweep falls back to the sweep
        *number*, and on a partial volume that is some unrelated direction:
        following 331 degrees through 2023-06-12 lands on 80 degrees at
        08:34, because that frame holds just six sweeps and none of them
        points that way.

        Answered in one request for the whole series rather than per frame,
        so playback is not waiting on a round trip between frames.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)
        lock = _angle_lock(request.args)
        series = q.scan_series(conn, scan)
        frames = series["frames"]
        if lock["angle"] is None or len(frames) > SERIES_ANGLE_LIMIT:
            return jsonify({"frames": [], "applied": False,
                            "count": len(frames)})

        out = []
        for frame in frames:
            row = q.get_file(conn, frame["id"])
            if not row:
                continue
            found = _locked_sweep(row, 0, request.args)
            out.append({
                "id": frame["id"],
                "sweep": found["sweep"],
                "matched": bool(found["matched"]),
                "angle": found["angle"],
            })
        return jsonify({"frames": out, "applied": True, "count": len(frames)})

    @app.route("/render/<int:file_id>/cached.json")
    def render_cached_view(file_id: int):
        """Which sweeps of this scan are already rendered, for these settings.

        The page prefetches along the sweep axis, but only sweeps the
        server already holds - fetching one it does not would put a fresh
        render in front of whatever the user asks for next. Timings cannot
        answer this: on a slow link a cached figure is slow to arrive too.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)
        params = _render_params(request.args)
        params.pop("sweep", None)
        inventory = sweep_inventory(scan["path"])
        ready = cached_sweeps(
            scan["path"], scan_type=scan["scan_type"],
            n_sweeps=inventory["n_sweeps"], **params
        )
        return jsonify({"n_sweeps": inventory["n_sweeps"], "sweeps": ready})

    @app.route("/render/<int:file_id>.json")
    def render_geometry_view(file_id: int):
        """Where each panel sits in the PNG, and what range it covers.

        The page uses this to turn a drag over the image into a zoom window
        in kilometres. It comes from the same cached render as the PNG, so
        asking for it after the image has loaded costs nothing.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)

        params = _render_params(request.args)
        params["sweep"] = _locked_sweep(scan, params["sweep"],
                                        request.args)["sweep"]
        try:
            meta = render_geometry(
                scan["path"], scan_type=scan["scan_type"], **params
            )
        except RenderError as exc:
            return jsonify({"error": str(exc)}), 400
        return jsonify(meta)

    # ------------------------------------------------------- pre-rendering
    @app.route("/prerender/<int:file_id>", methods=["POST"])
    def prerender_start(file_id: int):
        """Warm the figure cache for the whole series this scan belongs to.

        Every sweep of every scan, not just the sweep on screen. A CCREST-M
        volume holds 16 to 68 sweeps and a PICASSO manual volume 18, so
        warming one sweep leaves the sweep slider as slow as it ever was -
        which is the half of the browsing a multi-sweep file is mostly about.

        One target is one *file*, and the sweeps inside it are expanded by
        whoever renders it. Expanding them here instead meant opening every
        file in the series to count its sweeps, which on the 1712-scan WOEST
        day took 1m47s of Lustre opens - all of it inside the request, and
        all of it holding the NetCDF lock, so nothing else could render
        either. The nodes have to open the files anyway.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)

        params = _render_params(request.args)
        # Not part of the job's identity: it covers every sweep, so the one
        # on screen does not distinguish one job from another.
        params.pop("sweep", None)
        series = q.scan_series(conn, scan)
        ids = [f["id"] for f in series["frames"]]
        targets = []
        for frame_id in ids:
            record = q.get_file(conn, frame_id)
            if record and Path(record["path"]).exists():
                targets.append((record["path"], record["scan_type"]))

        if not targets:
            return jsonify({"error": "no renderable scans in this series"}), 400

        job = prerender.start_job(
            _prerender_key(scan, params), targets, params)
        return jsonify(job.as_dict())

    @app.route("/prerender/<int:file_id>", methods=["GET"])
    def prerender_find(file_id: int):
        """A pre-render already running for these settings, if there is one.

        The page asks on load. A job outlives the page that started it -
        and, on the cluster, the web process too - so without this a reload
        or a server restart leaves a job running with nothing watching it,
        which looks exactly like a pre-render that never happened.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)
        params = _render_params(request.args)
        params.pop("sweep", None)
        job = prerender.find_job_by_key(_prerender_key(scan, params))
        return jsonify(job.as_dict() if job is not None else {})

    @app.route("/export/<int:file_id>.mp4", methods=["POST"])
    def export_start(file_id: int):
        """Encode the series this scan belongs to as a movie.

        The frames, and their order, come from the page rather than from the
        series query, because the player may be following one angle through
        a volume series and the movie has to match what was on screen. The
        ids are still looked up here, so a doctored list cannot reach a file
        outside the index.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan or scan["kind"] != "data":
            abort(404)

        params = _render_params(request.args)
        requested = request.args.get("frames", "")
        ids = [int(part) for part in requested.split(",") if part.strip().isdigit()]
        if not ids:
            ids = [f["id"] for f in q.scan_series(conn, scan)["frames"]]

        targets = []
        for frame_id in ids:
            record = q.get_file(conn, frame_id)
            if record and Path(record["path"]).exists():
                targets.append((record["path"], record["scan_type"]))

        try:
            fps = max(0.5, min(30.0, float(request.args.get("fps", 4))))
        except ValueError:
            fps = 4.0

        fields = "-".join(params.get("fields") or ["render"])
        name = (f"{scan['campaign']}_{scan['date']}_{scan['scan_type']}"
                f"_{fields}.mp4")
        key = "|".join([_prerender_key(scan, dict(params)),
                        ",".join(str(i) for i in ids), f"{fps:g}"])

        job = movie.start_job(key, targets, params,
                              Path(app.config["MOVIE_DIR"]), name, fps)
        return jsonify(job.as_dict())

    @app.route("/export/status/<job_id>")
    def export_status(job_id: str):
        job = movie.get_job(job_id)
        if job is None:
            abort(404)
        return jsonify(job.as_dict())

    @app.route("/export/cancel/<job_id>", methods=["POST"])
    def export_cancel(job_id: str):
        if not movie.cancel_job(job_id):
            abort(404)
        return jsonify(movie.get_job(job_id).as_dict())

    @app.route("/export/download/<job_id>")
    def export_download(job_id: str):
        job = movie.get_job(job_id)
        if job is None or job.status != "finished" or not job.path:
            abort(404)
        path = Path(job.path)
        if not path.exists():
            abort(404)
        return send_file(path, mimetype="video/mp4",
                         as_attachment=True, download_name=job.name)

    @app.route("/prerender/status/<job_id>")
    def prerender_status(job_id: str):
        job = prerender.get_job(job_id)
        if job is None:
            abort(404)
        return jsonify(job.as_dict())

    @app.route("/prerender/cancel/<job_id>", methods=["POST"])
    def prerender_cancel(job_id: str):
        if not prerender.cancel_job(job_id):
            abort(404)
        return jsonify(prerender.get_job(job_id).as_dict())

    @app.route("/image/<int:file_id>")
    def image_view(file_id: int):
        """Serve a stored quicklook PNG. Paths come from the index only."""
        conn = get_db()
        record = q.get_file(conn, file_id)
        if not record or record["kind"] != "quicklook":
            abort(404)
        path = Path(record["path"])
        if not path.is_file():
            abort(404)
        return send_file(path, mimetype="image/png",
                         max_age=3600, conditional=True)

    @app.route("/download/<int:file_id>")
    def download_view(file_id: int):
        conn = get_db()
        record = q.get_file(conn, file_id)
        if not record:
            abort(404)
        path = Path(record["path"])
        if not path.is_file():
            abort(404)
        return send_file(path, as_attachment=True, download_name=path.name)

    @app.route("/search")
    def search_view():
        conn = get_db()
        args = request.args
        page_size = min(args.get("limit", type=int, default=100), 1000)
        page = max(args.get("page", type=int, default=1), 1)

        params = dict(
            campaign=args.get("campaign") or None,
            scan_type=args.get("scan_type") or None,
            level=args.get("level") or None,
            period=args.get("period") or None,
            variant=args.get("variant") or None,
            date_from=(args.get("date_from") or "").replace("-", "") or None,
            date_to=(args.get("date_to") or "").replace("-", "") or None,
            time_from=(args.get("time_from") or "").replace(":", "") or None,
            time_to=(args.get("time_to") or "").replace(":", "") or None,
            elev_min=args.get("elev_min", type=float),
            elev_max=args.get("elev_max", type=float),
            azim_min=args.get("azim_min", type=float),
            azim_max=args.get("azim_max", type=float),
            field_name=args.get("field_name") or None,
            include_superseded=args.get("superseded") == "1",
        )
        if params["time_from"]:
            params["time_from"] = params["time_from"].ljust(6, "0")
        if params["time_to"]:
            params["time_to"] = params["time_to"].ljust(6, "9")

        submitted = any(
            v not in (None, False) for k, v in params.items()
            if k != "include_superseded"
        )
        results = (
            q.search_scans(conn, source=current_source(), limit=page_size,
                           offset=(page - 1) * page_size, **params)
            if submitted else {"total": 0, "rows": [], "limit": page_size,
                               "offset": 0}
        )

        return render_template(
            "search.html",
            params=params,
            raw_args=args,
            results=results,
            submitted=submitted,
            page=page,
            page_size=page_size,
            n_pages=(results["total"] + page_size - 1) // page_size,
            scan_types=q.distinct_values(conn, "scan_type",
                                         source=current_source()),
            levels=q.distinct_values(conn, "level",
                                     source=current_source()),
            periods=q.distinct_values(conn, "period",
                                      source=current_source()),
            variants=q.campaign_variants_available(conn,
                                                   source=current_source()),
            no_variant=q.NO_VARIANT,
        )

    # -------------------------------------------------------------- JSON
    @app.route("/api/campaigns")
    def api_campaigns():
        conn = get_db()
        return jsonify([
            {**campaign_overview(c),
             **q.campaign_summary(conn, c, current_source())}
            for c in source_campaigns(conn)
        ])

    @app.route("/api/campaign/<campaign>/days")
    def api_days(campaign: str):
        conn = get_db()
        if campaign not in source_campaigns(conn):
            abort(404)
        return jsonify(q.campaign_days(conn, campaign, current_source()))

    @app.route("/api/campaign/<campaign>/day/<date>")
    def api_day(campaign: str, date: str):
        conn = get_db()
        if campaign not in source_campaigns(conn):
            abort(404)
        return jsonify(q.day_scans(conn, campaign, date,
                                   source=current_source()))

    @app.route("/api/scan/<int:file_id>")
    def api_scan(file_id: int):
        """Everything the scan page displays for one scan.

        The time slider swaps frames without reloading, and uses this to keep
        the heading, file details, geometry and quicklooks in step with the
        image on screen.
        """
        conn = get_db()
        scan = q.get_file(conn, file_id)
        if not scan:
            abort(404)
        series = q.scan_series(conn, scan)
        # The sweep row has to be rebuilt per frame, not carried over from
        # whichever file the page was opened on: files in one series do not
        # all hold the same sweeps, which is the whole reason the time axis
        # follows an angle rather than a sweep number.
        try:
            sweeps = sweep_inventory(scan["path"])
        except Exception:                           # noqa: BLE001
            sweeps = {"n_sweeps": 1, "angles": [], "axes": [], "modes": []}
        found = _locked_sweep(scan, request.args.get("sweep", type=int,
                                                     default=0),
                              request.args)
        return jsonify({
            **scan,
            "name": Path(scan["path"]).name,
            "date_fmt": format_date(scan["date"]),
            "series_position": series["position"],
            "series_count": series["count"],
            "sweeps": sweeps,
            "sweep_resolved": found["sweep"],
            "sweep_matched": found["matched"],
            "quicklooks": [
                {
                    "id": image["id"],
                    "url": url_for("image_view", file_id=image["id"]),
                    "angle": image["angle"],
                    "angle_kind": image["angle_kind"],
                    "sweep": image["sweep"],
                    "qc_threshold": image["qc_threshold"],
                    "layout": image["layout"],
                }
                for image in q.quicklooks_for_scan(conn, scan)
            ],
        })

    # ------------------------------------------------------------ errors
    @app.errorhandler(404)
    def not_found(error):
        return render_template("error.html", code=404,
                               message=str(error)), 404

    @app.errorhandler(500)
    def server_error(error):  # pragma: no cover
        return render_template("error.html", code=500,
                               message=str(error)), 500

    return app


# -------------------------------------------------------------- helpers

def _prerender_key(scan, params: dict) -> str:
    """Identity of a pre-render job: which series, with which settings.

    Shared by starting a job and by looking one up, because the two must
    agree exactly or a reload would never find the job it just started.
    ``params`` must already have had ``sweep`` removed - a job covers every
    sweep, so the one on screen is not part of its identity.
    """
    return "|".join(
        [str(scan.get(column)) for column in q.SERIES_KEY]
        + [repr(sorted(params.items()))]
    )


def _angle_lock(args) -> dict:
    """The angle the page is following along the time axis, if any.

    Sent as ``lock`` (degrees) and ``lockaxis`` (``az``/``el``). Kept out of
    _render_params because it is resolved against one particular file and
    then thrown away: what reaches the renderer, and the cache key, is the
    concrete sweep number it resolved to.
    """
    angle = args.get("lock", type=float)
    axis = args.get("lockaxis", "")
    return {"angle": angle, "axis": axis if axis in ("az", "el") else ""}


def _locked_sweep(scan, sweep: int, args) -> dict:
    """Resolve the requested sweep against the angle being followed."""
    lock = _angle_lock(args)
    if lock["angle"] is None:
        return {"sweep": sweep, "matched": False, "angle": None, "axis": ""}
    try:
        return resolve_sweep(scan["path"], sweep, lock["angle"], lock["axis"])
    except Exception:                               # noqa: BLE001
        # An unreadable file is the renderer's problem to report, not a
        # reason to fail before it is even asked.
        return {"sweep": sweep, "matched": False, "angle": None, "axis": ""}


def _render_params(args) -> dict:
    """Render options from a query string, shared by rendering and prerender.

    Both paths must derive identical options or the pre-rendered frames would
    be cached under different keys from the ones the page then requests.
    """
    qc = args.get("qc", type=int, default=DEFAULT_QC_THRESHOLD)
    theme = args.get("theme", "light")
    basemap = args.get("map", "off")
    view = args.get("view", "scan")
    return {
        "fields": args.getlist("field") or list(DEFAULT_FIELDS),
        "sweep": args.get("sweep", type=int, default=0),
        "qc_threshold": None if qc < 0 else qc,
        "ncols": args.get("ncols", type=int, default=2),
        "max_range_km": args.get("range", type=float),
        "max_height_km": args.get("height", type=float, default=12.0),
        "theme": "dark" if theme == "dark" else "light",
        "zoom": _zoom_window(args),
        # Whitelisted, because this reaches a cache key and a file read.
        "basemap": basemap if basemap in BASEMAPS else "off",
        # Scan geometry, or time against range; whitelisted for the same
        # reason.
        "view": view if view in VIEWS else "scan",
        "show_angles": _flag(args, "angles"),
        # Sort the rays by angle before drawing instead of keeping the
        # order they were collected in, which is the default. Costs nothing
        # in fidelity and makes the picture independent of the direction
        # the dish was travelling.
        "angle_order": _flag(args, "angleorder"),
        # Height drawn at the same scale as range. Only an RHI changes:
        # a PPI is a map and is always drawn with equal axes.
        "equal_axes": _flag(args, "equalaxes"),
        # Where the user clicked in the scan panel, in kilometres on that
        # panel's own axes. The server turns the point into a ray rather
        # than the browser, because inverting an RHI panel back to an
        # elevation needs the same 4/3 earth model Py-ART drew it with.
        # Folded away outside the ray view, for the reason _normalise_view
        # folds the base map away in a time-range one: no other view draws
        # anything different for them, so leaving them in would give the
        # same figure a fresh cache entry for every point ever clicked.
        "ray_x": args.get("rayx", type=float) if view == "ray" else None,
        "ray_y": args.get("rayy", type=float) if view == "ray" else None,
        # The interval selected on the antenna-angle strip, in seconds
        # from the first ray of the sweep. Not folded away by view: it
        # narrows the rays drawn, which every view renders differently.
        "ray_from": args.get("rayfrom", type=float),
        "ray_to": args.get("rayto", type=float),
        # The ray addressed by angle rather than by clicked point. This is
        # what ray playback steps along, so it is folded away outside the
        # ray view like the click is.
        "ray_angle": args.get("rayangle", type=float) if view == "ray" else None,
    }


def _flag(args, name: str) -> bool:
    """A checkbox-style query parameter.

    An unticked checkbox sends nothing at all, so presence is the signal;
    the explicit off values are accepted too, for a URL written by hand or
    by something that always sends the parameter.
    """
    value = args.get(name)
    if value is None:
        return False
    return value.strip().lower() not in ("", "0", "false", "off", "no")


def _zoom_window(args) -> dict | None:
    """The ``xmin``/``xmax``/``ymin``/``ymax`` zoom window, in km, if given.

    Each axis is taken on its own, and either may be absent: a ray plot
    zooms along range only, because its stacked panels are in different
    units up the y axis and one window could not describe them all. A
    degenerate or half-written pair is dropped rather than rendered, so a
    truncated URL still draws something.
    """
    def bounds(lo_key: str, hi_key: str):
        try:
            lo, hi = float(args[lo_key]), float(args[hi_key])
        except (KeyError, TypeError, ValueError):
            return None
        return (lo, hi) if hi > lo else None

    box = {}
    for lo_key, hi_key in (("xmin", "xmax"), ("ymin", "ymax")):
        pair = bounds(lo_key, hi_key)
        if pair:
            box[lo_key], box[hi_key] = pair
    if not box:
        return None
    # Rounded so that two drags a fraction of a pixel apart share a cache
    # entry rather than each costing a fresh render.
    return {k: round(v, 3) for k, v in box.items()}


def _build_calendar(days: list) -> list:
    """Group indexed days into month grids for the calendar view."""
    by_date = {d["date"]: d for d in days}
    if not by_date:
        return []

    months = sorted({d[:6] for d in by_date})
    out = []
    for month_key in months:
        year, month = int(month_key[:4]), int(month_key[4:6])
        weeks = []
        for week in calendar.Calendar(firstweekday=0).monthdatescalendar(year, month):
            row = []
            for day in week:
                key = day.strftime("%Y%m%d")
                row.append({
                    "day": day.day,
                    "date": key,
                    "in_month": day.month == month,
                    "info": by_date.get(key),
                })
            weeks.append(row)
        out.append({
            "key": month_key,
            "label": dt.date(year, month, 1).strftime("%B %Y"),
            "weeks": weeks,
        })
    return out


def _build_timeline(scans: list) -> dict:
    """Lay scans out along a 24-hour axis as percentage offsets."""
    # The key is "events", not "items": Jinja resolves ``timeline.items`` to
    # dict.items before it looks for a key of that name.
    events = []
    for scan in scans:
        time_str = scan.get("time") or ""
        if len(time_str) != 6:
            continue
        seconds = (
            int(time_str[:2]) * 3600 + int(time_str[2:4]) * 60 + int(time_str[4:])
        )
        duration = scan.get("duration_s") or 60
        events.append({
            "id": scan["id"],
            "left": seconds / 864.0,                       # % of 24 h
            "width": max(duration / 864.0, 0.25),
            "scan_type": scan.get("scan_type") or "",
            "time_fmt": scan.get("time_fmt") or "",
            "level": scan.get("level") or "",
        })
    return {
        "events": events,
        "hours": [{"hour": h, "left": h / 24.0 * 100.0} for h in range(0, 25, 3)],
    }


def _error_image(message: str) -> Response:
    """Render an error message as a PNG so broken tiles stay visible.

    Uses the object-oriented Figure API, not pyplot: this runs in the request
    thread and pyplot's global state is not thread-safe.
    """
    import io

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(7, 2.4))
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    ax.text(0.5, 0.5, message, ha="center", va="center", wrap=True,
            fontsize=10, color="crimson", transform=ax.transAxes)
    ax.set_axis_off()
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=100, bbox_inches="tight")
    return Response(buffer.getvalue(), mimetype="image/png", status=200)


app = create_app()
