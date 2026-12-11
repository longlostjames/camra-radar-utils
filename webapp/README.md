# CAMRa data browser

A small Flask web app for browsing and visualising processed CAMRa campaign
data. It indexes the processed-data tree, then serves a campaign calendar, a
per-day scan timeline, a scan detail page that renders any field straight from
the NetCDF, the stored quicklook images, and a geometry search across campaigns.

It covers all three places CAMRa data lives on JASMIN — see
[Sources](#sources) — including the 1999–2013 CEDA archive, whose older
CF-1.0 files it reads and plots alongside the modern CfRadial ones.

## Quick start

```bash
cd webapp
./run.sh            # builds the index on first run, then serves on port 5000
```

From your own machine:

```bash
ssh -L 5000:localhost:5000 <user>@sci-vm-01.jasmin.ac.uk
```

then open <http://localhost:5000>.

`run.sh` activates the `cao_3_11` conda environment (override with `CONDA_ENV`
and `CONDA_BASE`) and takes an optional port argument: `./run.sh 8080`.

## Sources

The same instrument's output lives in three places on JASMIN, and they are
**not copies of one another**. They hold different periods, in different
directory layouts, and in the old archive's case a different file format. So
the picker in the top bar is a choice of which holding to look at, not a
choice of mirror.

| Source | Root | Holds |
|---|---|---|
| `gws` | `/gws/pw/j07/ncas_obs_vol2/cao/processing/ncas-radar-camra-1` | The working tree, one directory per campaign. Where processing happens. |
| `ceda-cao` | `/badc/ncas-cao/data/ncas-radar-camra-1` | Archived releases of the modern processed data. Currently WOEST. |
| `ceda-chilbolton` | `/badc/chilbolton/data/radar-camra` | The 2000–2013 archive: ~78,000 scans, CF-1.0 format, one continuous record presented as a single pseudo-campaign. |

Switching source reloads the front page, because a campaign or a day in one
holding need not exist in another. Everything below the picker — the campaign
list, the calendar, the day table, search — then shows only that source.

The choice rides on a `?source=` parameter that every generated link carries
(`app.url_defaults`), so it cannot be dropped by a link added later. Routes
addressed by file id are the exception: a file id already names a holding, so
`/scan/<id>` reads the source off the row.

Campaign names are not unique across sources — WOEST is both a working tree
and an archived release — so `source` is part of the primary key everywhere it
matters, including `SERIES_KEY`. Without that, the time slider would step
between two different processings of the same minute.

### Reading the old archive

Files under `/badc/chilbolton` predate CfRadial. `plotting._read_chilbolton_cf`
assembles a Py-ART `Radar` from them directly, which means coping with two
conventions inside that one archive:

- **2000–2005** wrote each scan as a *pair* of files, `-ref` (Zh/Zdr/Ldr) and
  `-dop` (phi_dp and the velocities), with lower-case names, `azim`/`elev`
  angles, `altitude`, and **range in kilometres**.
- **2005–2013** wrote one file per scan using `ZED_H`/`PDP`/… ,
  `azimuth`/`elevation`, `height`, and range in metres.

`CHILBOLTON_FIELD_ALIASES` maps both onto the modern names so one set of
colour maps covers the lot and the field checkboxes keep their familiar
labels across a source switch. The aliases are applied only to files that are
actually CF-1.0 (`_is_chilbolton_cf`), because short names such as `v` could
mean something else in a CfRadial file.

Two conversions are worth knowing about, since both are silent when wrong:
range is scaled to metres when the file says `km`, and time is normalised from
"hours since midnight" to seconds — Py-ART's title helper does `int(time[0])`
before converting, which costs nothing on a seconds-based file but captioned
an 08:20 scan as 08:00 here.

## Building the index

The app reads a SQLite index rather than walking the filesystem per request.

```bash
python build_index.py                      # all sources, ~80 s
python build_index.py --campaign kasbex    # just one campaign
python build_index.py --source gws         # just one holding
```

The replacement unit is (source, campaign), so rebuilding one never wipes
another's rows.

That fast pass records every data and quicklook file, parsing dates, scan
types, levels, periods, versions and quicklook angles out of the filenames and
directory layout.

Sweep geometry (sweep/ray/gate counts, fixed angles, azimuth and elevation
ranges, durations, field lists) needs the NetCDF headers, which is far slower —
about 70 ms per file, so roughly 20 minutes for the whole tree:

```bash
python build_index.py --deep --campaign kasbex
python build_index.py --deep --source gws
python build_index.py --deep                  # everything
```

The deep scan is **incremental and resumable**: files already scanned and
unchanged are skipped, so it is safe to interrupt it and run it again, or to
run it campaign by campaign. Re-running the fast pass preserves deep-scan
results.

Everything works without the deep scan — the geometry columns are simply blank,
and geometry search falls back to the angle encoded in matching quicklook
filenames.

Useful flags: `--force` (re-read headers even if already scanned), `--limit N`
(stop after N files), `--deep-only` (skip the filesystem pass), `--db PATH`,
`--data-root PATH`, `--source ID` (repeatable).

With no `--campaign` the deep scan covers every campaign *in the index*, not
the configured list, so the archive's own pseudo-campaign is included.

## Layout

| Path | Purpose |
|---|---|
| `camra_browser/config.py` | Paths, source and campaign registries, field colour maps and limits |
| `camra_browser/naming.py` | Parses the several CAMRa filename conventions |
| `camra_browser/scanner.py` | Walks each source; one directory-layout parser per holding |
| `camra_browser/index.py` | SQLite schema, fast index build, deep scan |
| `camra_browser/queries.py` | Read-side queries used by the views |
| `camra_browser/metadata.py` | Loads and normalises `campaigns/*_project.yml` |
| `camra_browser/plotting.py` | Py-ART rendering, with an on-disk figure cache |
| `camra_browser/prerender.py` | Pre-render jobs; picks the thread or LOTUS backend |
| `camra_browser/batch.py` | Submitting, watching and cancelling LOTUS array jobs |
| `camra_browser/render_worker.py` | What one LOTUS array task runs |
| `camra_browser/app.py` | Flask routes |
| `camra_browser/serve.py` | Local server entry point |
| `build_index.py` | Index CLI |

## Pages

- `/` — campaigns in the selected source, with scan, day and quicklook counts,
  and what the other sources hold
- `/campaign/<campaign>` — calendar shaded by scans per day, plus a day table
- `/campaign/<campaign>/metadata` — project YAML: PI, grant, abstract, instruments
- `/campaign/<campaign>/day/<date>` — 24-hour timeline and scan table
- `/scan/<id>` — rendered fields, in scan geometry or as time against range,
  with an optional antenna-angle strip, the scan's geometry, stored
  quicklooks, navigator, base map on PPIs, drag to zoom
- `/search` — filter by campaign, type, level, period, date, time of day,
  elevation/azimuth range and field

JSON equivalents live under `/api/campaigns`, `/api/campaign/<c>/days`,
`/api/campaign/<c>/day/<date>` and `/api/scan/<id>`. Figures come from
`/render/<id>.png`, and `/render/<id>.json` reports where that figure's panels
sit in it.

## The navigator

A file can be browsed along **two axes**, and either may be the only one
present:

- **Time** — the scans either side of this one in the series.
- **Sweep** — the sweeps inside this volume (§Multi-sweep volumes).

They live in one panel as two named rows, built in `scan.html` under
`.navigator`. That naming is the point. They were once an unlabelled bar in
the slider panel and another unlabelled bar up among the field checkboxes,
which read as the same slider drawn twice; a reader had no way to tell which
was which. Each row now carries its axis name on the left, the two line up
under it, and the rows share one delay select and one description line.

Only one axis can play at a time — there is a single render lane and they
would otherwise queue behind each other — so **starting one stops the other**,
and the **Loop** and **Delay** controls are shared rather than duplicated.

**Loop** decides what happens at the end of a run: unticked, playback stops
on the last frame (or last sweep); ticked, it starts again from the first.
It is read at the moment the end is reached rather than when Play was
pressed, so ticking it mid-run takes effect on that pass. A one-frame series
or a single-sweep volume still stops either way — there is nothing to loop
through, and wrapping would re-request the same figure for ever.

Note that this is separate from the Play button's own behaviour of
restarting when pressed while already *parked* on the last frame, which has
always been there and is not affected by the toggle.

A CCREST-M RHI scan has only the sweep row: those files are a one-frame
series holding 5 to 68 repeated RHIs at one azimuth, so the sweeps *are* the
time sequence. Before the sweep row got a Play button they had no way to be
animated at all. When the time row is absent the arrow keys and space drive
the sweep row instead.

Both play buttons wait for each render rather than running on a fixed timer,
so a cold volume plays as fast as it can draw instead of dropping most of its
sweeps. The sweep button goes through `applyQuery()` rather than `reload()` —
`reload()` is the user-initiated form and stops playback, which is right for a
field checkbox and fatal for the thing asking for the next sweep.

### Following an angle along the time axis

Stepping from frame to frame keeps the **angle**, not the sweep number.

Files in one series do not all hold the same sweeps. The WOEST RHI volumes
on 2023-06-13 normally hold 20 azimuths, but the 13:41 one holds 18 — 44°
and 60° are missing — so from that frame on, sweep 14 is 293° where it had
been 270°. Stepping by number therefore swings the animation onto a
different azimuth part-way through, which looks exactly like the weather
having moved.

So the page sends the angle it is following as `lock` (degrees) and
`lockaxis` (`az`/`el`), and `plotting.resolve_sweep()` picks whichever sweep
of that file points closest, within `ANGLE_LOCK_TOLERANCE` (3°). Those
volumes step 15–25° between sweeps and the same nominal azimuth wobbles by
about 0.01° between files, so the tolerance separates them cleanly.
`angle_difference()` compares the short way round, because CAMRa writes the
same sweep as `0.0` in one file and `360.0` in the next.

Resolution happens **before** the cache key is computed, so the cache stays
keyed on the concrete sweep and two different locks that land on the same
sweep share one entry. That means a header read per frame, which is why
`sweep_inventory()` is memoised on (path, mtime) — otherwise following an
azimuth would add a ~60 ms Lustre open to every frame of every pass.

Matching is axis-aware: an elevation of 1.5 and an azimuth of 1.5 are not
the same sweep, and a PICASSO `man` volume holds both kinds in one file.

**Frames without the angle are skipped.** Picking the nearest sweep is not
enough on its own, because some frames have no sweep at that angle at all,
and falling back to the sweep *number* then lands somewhere unrelated.
Following 331° through 2023-06-12 used to show 80° at 08:34, where the
volume holds only six sweeps and none points that way. So when an angle is
locked the time axis drops those frames: that series steps through 5 scans
of its 8, and the navigator note says which.

The whole series is resolved in one request — `GET
/series/<id>/angles.json?lock=&lockaxis=` — when the lock changes, rather
than per frame, so playback never waits on a round trip between frames.
`SERIES_ANGLE_LIMIT` (400) caps how many files one call will open; across
905 series groups in this tree the longest containing a multi-sweep volume
is 15 frames, so the cap is a safety net for a differently-laid-out tree
rather than something that bites here. Over the cap, the filter is simply
not applied.

Two details that make this work on real files:

- The 10:01 volume on 2023-06-12 is scanned in **reverse** (348° down to
  0°), so 331° is sweep 1 there and sweep 18 everywhere else. Following
  the angle handles that for free; following the number would not.
- The frame on screen is never filtered out — the angle came from it.

Where a frame is shown that is not the locked angle (stepping manually
onto one, say), `sweep_matched` comes back false and the readout says so in
`.sweep-unmatched` with a tooltip. A silent substitution is the thing worth
avoiding here: the animation would simply appear to jump.

Single-sweep files send no lock at all, so the URLs — and therefore the
cached figures — for the bulk of the tree are unchanged.

Two wiring details that are easy to break:

- The sweep slider is `name="sweep"` but sits **outside** `#render-controls`,
  tied to it by `form="render-controls"` so the no-JS submit still carries it.
  `buildQuery()` therefore looks it up document-wide, not within the form.
- The time row's play button and slider are looked up **within**
  `#time-slider`, not document-wide. The sweep row has a `.btn-play` of its
  own for the same styling and sits earlier in the document, so an unscoped
  `querySelector` hands the time row the sweep button.

A series is the set of scans sharing campaign, date, scan type, processing
level, period, subdirectory variant, stream and product version — so stepping
only ever changes the time, never the kind of plot. Those last three matter:
without them about 2,200 timestamps in the tree are ambiguous, because
CCREST-M keeps `ts` time-series copies beside the ordinary files and WOEST
holds v1.0.0 and v1.0.1 of the same sweep in one directory. The grouping key
is `SERIES_KEY` in `queries.py`.

The whole page follows the slider, not just the image: heading, breadcrumb,
file details, geometry and stored quicklooks are refreshed from
`/api/scan/<id>` on every frame, and the address bar is kept on the scan being
shown, so a reload or a shared link lands on that frame with the same fields,
sweep and QC threshold.

Dragging scrubs live, and the page keeps **one render request in flight at a
time**. This matters more than it sounds: the server renders sequentially
behind a single lock, so firing a request at every slider movement does not
make anything arrive sooner — it puts the frame you are looking at behind a
queue of frames you have already scrubbed past. There is one slot for "what
is wanted next" that later positions overwrite, so a drag of any length costs
two renders rather than one per step. Prefetching uses the same lane, one
frame at a time, and only when nothing is waiting on it.

How hard the page throttles depends on how fast frames are actually coming
back, which it measures rather than assumes. A series already in the figure
cache — pre-rendered, or just visited before — returns in tens of
milliseconds, and scrubbing it updates the picture on essentially every
frame. A series being rendered from scratch takes seconds a frame, and there
the page waits for the drag to pause before committing the lane, so the frame
you stop on is not stuck behind ones you passed over.

### Prefetching the sweep axis

Stepping a sweep used to cost a full round trip even on a volume that had
been pre-rendered. The figure was on the server's disk, but the browser had
never seen that URL — so the spinner appeared on every step, which looks
exactly like the server re-rendering each sweep. On localhost that is 40 ms
and easy to miss; over an SSH tunnel, with a 225 kB PNG, it is 300 ms and
the whole feel of the control.

Two things fixed it.

**The browser is asked what it has, by URL.** The client's "already loaded"
map is keyed on the image URL instead of the frame index, and is never
cleared. An index-keyed map had to be thrown away whenever the query
changed — which is every single sweep step — so going back over sweeps you
had just looked at re-requested them and flashed the spinner. The URL is
what the browser itself keys on, so the two cannot disagree.

**The server is asked what it has, by sweep.**
`GET /render/<id>/cached.json?<render query>` returns the sweeps already in
the figure cache (one `stat` each, no file opened, ~70 ms for 64 sweeps),
and the page quietly pulls in three either side of the one on screen.

That list has to come from the server. The obvious shortcut — prefetch when
frames have *lately been arriving quickly* — measures the network, not the
cache: over a slow link a cached figure also takes a few hundred
milliseconds, so a timing threshold switched the prefetch off at exactly the
latency where it mattered most. Measured over a simulated 40 ms link:

| | before | after |
|---|---|---|
| pre-rendered volume, paced stepping | 315 ms | **11 ms** |
| not pre-rendered | 6.9 s | 6.9 s |

The second row is the point of the gate. Those prefetches run outside the
single-frame lane, so they must never cause a render — and a cache hit
returns from `_render_cached` *before* it takes the render lock, so one
cannot get in front of what you ask for next. On a cold volume the list is
empty and nothing is prefetched at all.

The field checkboxes, sweep and QC threshold also apply in place rather than
reloading the page, and the figure keeps the familiar DBZ / VEL / ZDR / LDR
panel order whatever order you tick them in — that order is the key order of
`FIELD_STYLES` in `config.py`. Without JavaScript the controls fall back to a
normal form submit.

### Pre-rendering

The pre-render button renders **every sweep of every frame** of the current
series with the current settings, with a progress bar and an ETA; it becomes
"Cancel pre-render" while it runs and you can keep browsing. Once it
finishes, scrubbing, playback and the sweep slider are all immediate.

Every sweep, not just the one on screen: on a volume (§Multi-sweep volumes)
the sweep slider is most of the browsing, and warming one sweep of each file
leaves it exactly as slow as it was.

**A unit of work is one scan, and whoever renders it expands the sweeps.**
Targets are `(path, scan_type)` pairs; `render_worker.py` and the thread
backend each call `sweep_inventory()` on the file they are about to render
and loop over what they find. Counting the sweeps in the web process
instead — which is how this was first written — meant opening every file in
the series inside the request, and on the 1712-scan WOEST day of 2023-08-24
that took **1m47s**, all of it holding the NetCDF lock, so nothing else
could render while it ran. The same submit now takes 3.4 s. The nodes have
to open the files anyway.

The cost of that is a coarser progress bar: it counts scans, so a one-scan
volume goes straight from 0/1 to 1/1 however many sweeps are inside. The
button says how many that is — "every sweep — 64 in this volume" — and it
is a fair trade for a button that does not freeze the server for two
minutes.

Sweep counts are therefore never assumed to be uniform across a series, and
they are not: `20180207-150730_man` holds 9 sweeps where
`20180207-160324_man` holds 18. Since `_draw` no longer falls back to sweep
0, a uniform guess would have queued nine sweeps that do not exist and
counted them all as failures.

It sits with the figure, not inside the navigator, and is offered for a
**single scan** as well as a series — which is the case that needs it most. A
file too big for this server's memory budget is refused interactively
(§Rendering) but renders perfectly well on a compute node, so pre-rendering
is the only way to see it; the page says so when that applies. Those files
are common in CCREST-M, where a quarter of scans are also one-frame series
and so have no slider at all.

Changing fields, QC, theme, the plot view, the angle strip or the zoom
window produces a different cache key,
so pre-render that combination again if you want it smooth — pre-rendering a
zoomed series is a good way to animate one feature across a day. The sweep is
the exception: a job covers all of them, so changing sweep alone never needs
a second job.

There are two backends, chosen by `CAMRA_PRERENDER_BACKEND`. The default,
`auto`, uses LOTUS when `sbatch` is on the PATH and threads otherwise, so the
app still works off the JASMIN sci machines.

**On LOTUS** (`camra_browser/batch.py`, `camra_browser/render_worker.py`) a
job is submitted as an array, and the progress bar names the SLURM job it is
watching. This is the better backend for anything beyond a few frames:

- **It is parallel.** The thread backend renders one frame at a time, because
  all rendering goes through a single lock. An array of *n* tasks renders *n*
  frames at once. A 17-frame RHI series took about 30 s across 3 tasks.
- **It renders what the server will not.** The web process holds a small
  memory budget (§Rendering) and refuses field sets that would exhaust it. A
  task has its own allocation, so the script raises
  `CAMRA_RENDER_BUDGET_GB` to three-quarters of `--mem`. The budget check
  sits behind the cache lookup, so **once a task has cached a figure the
  server will happily serve it** — a four-field render of a 1.1 GB CCREST-M
  file is refused interactively but served in milliseconds after
  pre-rendering.
- **It costs the web process nothing**, so up to eight jobs may be in flight
  at once, against two for threads.

Nothing is shipped to the nodes: they mount the same home directory, group
workspace and conda environment, and the figure cache is content-hashed and
written atomically, so any number of tasks can fill it without coordinating.
Frames are dealt to tasks round-robin rather than in blocks — render cost
varies a lot across a day, and neighbouring frames are the ones most likely
to be alike.

Progress is counted from marker files the tasks leave in the job directory,
not from the scheduler: that keeps per-second polling off SLURM, and it stays
right for frames that were already cached. The scheduler is consulted every
few seconds, only to notice a job that died without finishing. Cancelling
writes a `cancel` marker — tasks stop at the next frame boundary, so
part-finished work stays cached — and then `scancel`s whatever is still
queued.

### Jobs outlive the web process

A batch job keeps rendering if the server restarts — or is killed, which on
a shared sci machine is routine rather than exceptional. The figures still
land in the cache, so the *work* was never the problem; what used to break
was every sign of it. The in-memory job vanished, `/prerender/status/<id>`
started 404ing, the progress bar froze with the button stuck on "Cancel
pre-render", and clicking the button again queued a duplicate of work
already running. From the user's seat that is indistinguishable from a
pre-render that never happened.

So a batch job is **recoverable from its directory**. `job.json` carries the
job key and submission time alongside the frames, `slurm_id` is on disk
already, and `prerender._adopt()` rebuilds a `PrerenderJob` from them:

- `/prerender/status/<id>` adopts rather than 404s.
- `GET /prerender/<file_id>?<render query>` returns a job already running
  for those settings, and the page asks on load, so a reload re-attaches to
  the bar. Asked once, at load — after the field set changes, a job for the
  old settings is not the one that page wants to watch.
- `find_job_by_key()` checks disk too, so clicking the button cannot
  duplicate a job that is already queued.

`cleanup()` records the outcome in `finished.json` **before** deleting the
marker directories. Without that, a later process adopting a finished job
would count zero markers, see the scheduler report `COMPLETED`, and declare
the job a failure — worse than the 404 it replaced.

Only batch jobs can be adopted. A thread job died with the process running
it, and there is nothing on disk to pick up.

Jobs are tracked in the web process, so restarting the server loses sight of
a running one. The array keeps going and the cache still fills; you just
won't see the bar finish.

If submission fails for any reason — no scheduler, a bad account, a full
queue — the job falls back to rendering in-process and says so. It is slower,
not broken.

Job state and logs live under `_render_cache/_jobs/<job-id>/`; the task logs
are kept after a job finishes, which is the first place to look if one fails.

## Rendering

The scan page renders fields server-side with Py-ART, using the same colour
maps and limits as the `make_*_quicklooks.py` scripts (`HomeyerRainbow` for
reflectivity and ZDR, `balance` for velocity, `SpectralExtended` for spectral
width and SNR). Velocity limits come from the file's own
`field_limit_lower`/`field_limit_upper` attributes where present.

Where a file carries `QC_<field>` companions, gates above the QC threshold are
masked. The threshold defaults to 7 and is editable on the page; set it to `-1`
to disable filtering.

**Every read of a NetCDF file is serialised behind `plotting._NETCDF_LOCK`,
and that is not optional either.** The HDF5 library under `netCDF4` is, in
the ordinary conda build, not compiled thread-safe, and the dev server is
threaded. Two threads reading two *different* files at once is enough to
take the whole process down with a SIGSEGV — reproduced in about 25 seconds
with three header readers running against one Py-ART reader. Nothing is
logged: the process is simply gone, which makes it a miserable thing to
diagnose from a crash after the fact.

Everything that opens a file goes through that lock: `_read_radar`,
`available_fields`, `sweep_inventory` and `_check_memory_budget`. It is a
*different* lock from `_RENDER_LOCK`, held only around the file access and
never around drawing, so a page asking for a sweep list waits on somebody
else's read but not on their figure. Nothing may take `_RENDER_LOCK` while
holding it.

(The deep scan in `index.py` also opens files, but it is a single-threaded
CLI in its own process, so it needs no lock. Concurrency *between*
processes is fine — this is a thread-safety problem, not a file-locking
one.)

**Every render ends with an explicit `gc.collect()`**, and that is not
optional. Matplotlib figures and Py-ART radar objects are woven through with
reference cycles, so finishing a render does not free them — only the cyclic
collector does, and its thresholds count allocations, so a numpy array
holding half a gigabyte counts the same as a small integer. Left to itself a
server grew by about 0.6 GB per render of a 662 MB file and reached 4 GB by
the sixth, which is how it ends up killed on a shared machine. With the
collect, memory stays flat at 0.62 GB over the same sequence and renders are
no slower.

The first render of a file takes a second or two; results are cached under
`_render_cache/` keyed on the file's mtime and the render parameters, so
repeat views are immediate. Delete that directory to clear the cache.

The key also carries `_RENDERER_REVISION` from `plotting.py`. **Bump it
whenever you change how a figure looks or where its panels sit**, or the
cache will quietly go on serving figures drawn by the old code — and in the
case of the panel geometry below, hand the browser a pixel mapping for a
figure it is no longer looking at.

### Base maps on PPIs

PPI panels can carry a coastline, chosen with the **Base map** control on the
scan page: *None*, *Coastline*, or *Land and sea* (a filled land/water
background beneath the echoes, so the gaps read as geography rather than as
blank paper). The control is hidden on a plain RHI, where range-against-height
axes make a coast meaningless, and hidden entirely when the map data is not
installed rather than offered and silently doing nothing.

Py-ART draws a PPI in kilometres east/north of the radar, not on a cartopy
`GeoAxes`. Rather than switch to `RadarMapDisplay` — which would move every
panel into projected coordinates and break drag-to-zoom, the kilometre axis
limits and the panel geometry the page publishes — the coastline is brought
the other way, into kilometres from the radar, and drawn on the ordinary axes.

The transform is **Py-ART's own** `geographic_to_cartesian_aeqd`, on the same
6370997 m sphere its `antenna_to_cartesian` uses. That is the exact inverse of
how the data got onto those axes, so the coast cannot drift against the echoes
the way an ellipsoidal transform would — about 0.2%, or 400 m at 200 km. The
pair is mutually consistent even though both are a fraction of a percent off a
WGS84 geodesic.

Geometry comes from Natural Earth at 10 m resolution, via cartopy's data
directory. Two things are deliberate:

- **Who may download it depends on where the render runs.** The web server
  has outbound access, so the first time somebody asks for a coastline it
  fetches the layer through cartopy's `natural_earth()` and caches it (about
  7 MB, ~2 s). LOTUS compute nodes have no route off site, so the pre-render
  worker calls `set_map_downloads(False)` and draws without a coastline
  instead. The same call there would not fail quickly — it would stall the
  task until the connection timed out, once per task across the array.
- **The parsed geometry is cached in memory**, keyed on the radar position
  and the plotted radius rounded up to 25 km. Reading the 10 m coastline
  takes about 0.9 s, which would otherwise be paid on every frame of a
  playback; with the cache a coastline frame costs the same as a bare one
  (0.36 s vs 0.38 s measured). The radius comes from the panel's final
  limits, so a zoomed view fetches only what it shows.

`CAMRA_MAP_DOWNLOAD` controls the first of those: `auto` (the default —
download unless the process is inside a SLURM job), `always`, or `never`. A
download is given `CAMRA_MAP_DOWNLOAD_TIMEOUT` seconds (60 by default) on a
throwaway thread, because cartopy calls `urlopen` with no timeout of its own
and can otherwise block indefinitely on a host that routes but gets no
answer. Exceeding the deadline costs one slow render, not a stuck process.

A layer that cannot be fetched is remembered as failed, so a site with no
outbound route pays the timeout once rather than on every frame, and the
**Base map** control stops being offered — the page does not advertise
something it has just discovered it cannot do.

To pre-seed the cache instead — worth doing if the server itself is also
offline — run this once from a host with outbound access. It writes to
`~/.local/share/cartopy`, which LOTUS nodes can see:

```python
from cartopy.io import shapereader
for name in ("coastline", "land", "lakes"):
    shapereader.natural_earth(resolution="10m", category="physical", name=name)
```

### Multi-sweep volumes

Many files hold a whole volume rather than a single sweep: CCREST-M has RHI
files with 16, 25 and 51 sweeps, and the PICASSO `man` files have 18. When a
file has more than one sweep the scan page shows a **Sweep row in the
navigator** (§The navigator) with prev/next, Play and a readout, instead of
the plain number box among the field checkboxes; it applies in place like the
other controls, and a `sweep=` in the URL beyond the end of the file is
clamped to 0 rather than rendering the wrong one.

`sweep_inventory()` in `plotting.py` supplies it, and reads the **NetCDF
header only** — the deep scan records the same thing but covers part of the
tree and takes twenty minutes, so the page would otherwise be ignorant of the
sweep count on most files. It never raises; a file it cannot read falls back
to the number box.

Two things about these volumes are easy to get wrong, and both were:

- **Geometry is per sweep, not per file.** A PICASSO manual volume mixes
  `manual_rhi`, `manual_ppi` and `vertical_pointing` sweeps in one file, so
  deciding RHI-vs-PPI from the filename or the scan type draws RHI sweeps on
  PPI axes. `_sweep_kind()` reads each sweep's own `sweep_mode`. That
  variable is stored as an `(nsweeps, 32)` masked array of single characters,
  so it needs `_decode_cf_string()` — `str()` on it returns a numpy repr in
  which nothing ever matches `"rhi"`, which is a silent, plausible-looking
  failure.
- **`fixed_angle` cannot be trusted.** In the PICASSO manual volumes it holds
  the mean *elevation* even for sweeps the same file labels `manual_rhi` —
  sweep 0 of `20180207-160324_man` declares 52.43° for a sweep whose rays sit
  at azimuth 265.6°. Both the readout and the figure title therefore derive
  the angle from the rays via `_derive_angle()`: the circular mean azimuth for
  an RHI (circular, so an RHI straddling 0° is not reported as pointing
  south), the median elevation otherwise. The readout labels it `az` or `el`,
  because within one manual volume that changes from sweep to sweep.

Sweeps covering a narrow sector at high elevation plot as a wide, shallow
strip in a square panel, since PPI panels hold an equal aspect ratio
(§Zooming). The whitespace is the honest result; drag a box to fill the pane.

### Time–range plots

The **Plot** control on the scan page chooses what the axes mean:

- **Scan geometry** (the default, `view=scan`) — a PPI, an RHI or a
  time-height VPT, as the sweep's own `sweep_mode` says.
- **Time–range (this sweep)** (`view=trange`) — the rays of the selected
  sweep in the order they were collected, time along the x axis and range
  along the beam up the y axis.
- **Time–range (whole file)** (`view=trange-file`) — the same for every ray
  in the file, sweep boundaries ignored.

This is the view for a question about *when* rather than *where*: a staring
record where the geometry is one direction and the interest is all in the
time axis, the clutter and melting-layer signatures that lie flat in range
while a scan sweeps past them, or whether a volume's sweeps were collected
back to back or hours apart.

Py-ART has no display for it. `plot_vpt` is the nearest, and it converts
range to height on the assumption of a vertically pointing beam, so the
mesh is built directly in `_plot_time_range`. Three details are deliberate:

- **The x axis carries elapsed seconds, not matplotlib dates**, labelled
  with the absolute UTC time by `_clock_formatter`. The zoom window is
  round-tripped through the URL rounded to three decimals (below), which on
  a date number is a resolution of about ninety seconds — coarser than most
  of these records are long. The tick precision follows the axis limits at
  draw time, so a zoom gets hundredths and a long record does not.
- **Gaps are left blank.** `_time_segments` splits the rays wherever
  consecutive ones are more than three times the median spacing apart (or
  go backwards) and draws each run as its own mesh. Between the sweeps of a
  volume the antenna has to return to the start of the next, and on a
  CCREST-M file whose 20 sweeps span two and a half hours, painting that as
  one enormously wide column of gates would state that the radar saw
  something there for all of it. The slices are views on the field array,
  so splitting costs no memory.
- **The whole-file view is charged more against the memory budget**, via
  `_memory_multiplier`. Its mesh covers every ray in the file rather than
  one sweep's worth, which on a 203 MB, 20-sweep volume is 1.33 GB per
  extra field against 0.27 GB in a scan view — so with four fields it is
  refused where a scan view of the same file is not.

The **Base map** control goes away in these views, and in the whole-file
view the sweep axis is disabled: it draws every sweep, so stepping it would
be an operation with no effect. The whole-file view also folds `sweep` and
`map` out of its cache key, so the figure is rendered and stored once
rather than once per sweep.

### Antenna angles

**Angles vs time** (`angles=1`) adds a strip across the foot of the figure
tracing where the antenna was pointing: azimuth and elevation against the
same clock axis the time-range views use. Off by default — it costs 2.3
inches of figure height, and for a well behaved scan the type already says
what it would show.

It answers the questions the data panels cannot. Did the RHI sweep at the
rate it was meant to, or stall partway up? Is this volume twenty sweeps
back to back or twenty spread over two and a half hours? Was the antenna
actually parked while that "vertical pointing" record was taken? On a
whole-file time-range view of a CCREST-M volume the elevation trace is a
row of sawtooths with the gaps between clusters plainly visible, which is
the scan schedule drawn for you.

Four details:

- **It covers exactly the rays the panels above do** — one sweep, or every
  ray in the whole-file view — so the strip describes the figure it sits
  under, not the file in general.
- **Two scales, not one.** A sector PPI moves 20° in azimuth while
  elevation does not move at all; sharing one pair of limits would flatten
  whichever of them is the point of the scan. Azimuth takes the left axis
  and elevation a twinned right-hand one, the axis labels coloured to match
  their traces so nothing needs a legend box over the data. Elevation is
  dashed: when both angles are constant each trace sits dead centre of its
  own axis, and two solid lines in that position are one line with the
  other invisible underneath.
- **Neither axis is allowed to magnify noise.** A parked antenna wanders by
  a thousandth of a degree; autoscaled to that, the trace is a mountain
  range over an axis reading 90.0000 to 90.0020. `_ANGLE_MIN_SPAN` holds
  the window open to at least a degree, and the offset notation is off, so
  an angle reads as an angle.
- **Gaps and wraps break the line**, rather than being drawn through.
  `_time_segments` splits the record the same way the time-range mesh does,
  and `_break_at_wrap` cuts the azimuth trace where a surveillance PPI
  passes 360/0 — otherwise every revolution adds a vertical stroke the full
  height of the strip.

The strip is deliberately **not** in the `panels` list that
`/render/<id>.json` publishes, so a drag across it is not read as a zoom
window in degrees and then applied to panels measured in kilometres. It
does follow a zoom of the time axis in a time-range view, where the x axis
is shared, and `_align_angle_axis` pulls it to the width of the data panels
— they give up width to their colorbars and the strip has none, so left
alone the time under a feature in the mesh would not be the time above the
same place in the trace.

### Zooming

Drag a box on any panel and the figure is re-rendered over that window, at
full data resolution — not magnified, so gates that were a pixel wide become
properly resolved. Dragging again zooms further in; "Reset zoom" or a
double-click goes back out.

The window is four query parameters, `xmin`/`xmax`/`ymin`/`ymax`, so it
survives stepping through the series, changing fields or theme, a reload
and a shared link. Both axes are kilometres in a scan view; in a time-range
view the x axis is seconds from the first ray drawn, which is why changing
the **Plot** control clears the window rather than reapplying it to axes
where it would mean something else entirely. All four must be present and
the box non-degenerate; anything else renders the full view.

Turning a drag into kilometres needs to know where each panel sits in the
PNG. `/render/<id>.json` reports that — per panel, its pixel box and the
range it covers — produced by the same render as the image and cached beside
it. Two things in the renderer exist to keep that mapping honest:

- `fig.savefig` does **not** use `bbox_inches="tight"`. Cropping would make
  the file a different size from `figsize * dpi`, and the recorded axes
  positions would no longer land on the pixels the browser receives.
- A zoomed PPI keeps an equal aspect ratio, because it is a map: a kilometre
  east has to stay the same length as a kilometre north whatever shape the
  box was dragged in. Matplotlib honours that by shrinking the panel, so the
  figure height is chosen from the window's shape and the colorbars are
  moved to match their panel (`_align_colorbars`). RHIs are left free to
  fill the panel, as height against range is not a map.

## Light and dark

The toggle at the top right switches theme; with nothing chosen the app
follows the OS setting, and an explicit choice is remembered in
`localStorage`. The theme is applied by a tiny inline script before first
paint, so navigating does not flash white.

Dark mode covers the figures too, not just the chrome: `theme=dark` renders
with matplotlib's `dark_background` style, matching the `--dark` option of the
quicklook scripts, and is cached separately from the light version. Stored
quicklook PNGs were generated light and stay on a white backing.

Colours come from a validated data-visualisation palette — a single-hue blue
ramp for the calendar's scan counts and a fixed categorical order for scan
types. The dark values are a set of steps chosen for the dark surface, not an
inversion: the calendar ramp runs dark-to-light there, so the text ink on it
flips as well (`--ink-on-seq-*` in `style.css`).

## Configuration

All paths come from environment variables with the deployed defaults built in:

| Variable | Default |
|---|---|
| `CAMRA_DATA_ROOT` | `/gws/pw/j07/ncas_obs_vol2/cao/processing/ncas-radar-camra-1` |
| `CAMRA_CEDA_CAO_ROOT` | `/badc/ncas-cao/data/ncas-radar-camra-1` |
| `CAMRA_CEDA_CHILBOLTON_ROOT` | `/badc/chilbolton/data/radar-camra` |
| `CAMRA_DEFAULT_SOURCE` | `gws` |
| `CAMRA_CAMPAIGN_DIR` | `../campaigns` |
| `CAMRA_INSTRUMENT_YAML` | `../instrument_metadata.yml` |
| `CAMRA_INDEX_DB` | `webapp/camra_index.sqlite` |
| `CAMRA_RENDER_CACHE` | `webapp/_render_cache` |
| `CAMRA_RENDER_BUDGET_GB` | `3.0` |
| `CAMRA_JOB_DIR` | `<render cache>/_jobs` |
| `CAMRA_PRERENDER_BACKEND` | `auto` (`slurm` / `thread` to force one) |
| `CAMRA_MAP_DOWNLOAD` | `auto` (`always` / `never`) |
| `CAMRA_MAP_DOWNLOAD_TIMEOUT` | `60` seconds |

Pre-rendering on LOTUS takes these as well. An **account is required** — LOTUS
rejects a job without one, and without a QoS:

| Variable | Default |
|---|---|
| `CAMRA_SLURM_ACCOUNT` | `chil_atmos` |
| `CAMRA_SLURM_PARTITION` | `standard` |
| `CAMRA_SLURM_QOS` | `standard` |
| `CAMRA_SLURM_TIME` | `01:00:00` |
| `CAMRA_SLURM_MEM` | `24G` (a task's render budget is ¾ of this) |
| `CAMRA_SLURM_FRAMES_PER_TASK` | `8` |
| `CAMRA_SLURM_MAX_TASKS` | `32` |
| `CONDA_BASE` / `CONDA_ENV` | `~/miniforge3` / `cao_3_11` |

`FRAMES_PER_TASK` trades queue time against start-up: a task spends ten-odd
seconds activating conda and importing Py-ART, so one frame per task wastes
most of a short job. `MAX_TASKS` caps how much of the queue one click can
take.

Campaigns are registered in `CAMPAIGNS` in `config.py`. Only directories listed
there are indexed **from the GWS**, which keeps scratch copies such as
`woest_v1.0.1_discard` out of the browser. To add a campaign, add an entry with
its directory name, label and project YAML filename.

That registry applies to the `campaign`-layout sources only. The archives are
walked whole, and whatever campaigns they turn out to contain are read back out
of the index; `ARCHIVE_CAMPAIGNS` supplies display labels for ones that have no
project YAML. Sources themselves are registered in `SOURCES`, each with a root,
a directory `layout` (which parser in `scanner.py`) and a `reader` (how
`plotting.py` opens the file).

## Deploying for shared access

The included server is Flask's development server, which is fine for a
port-forwarded single user. For a shared deployment point a WSGI server at the
app object:

```bash
gunicorn -w 4 -b 0.0.0.0:8000 camra_browser.app:app
```

Use worker **processes**, not threads. Renders are serialised inside a process
by a lock in `plotting.py`, for two reasons: matplotlib figures must not be
driven from several threads at once, and concurrent renders of large files
would multiply the memory estimate described below. The slider prefetches
several frames at a time, so this path really is hit concurrently; processes
are what actually buy parallelism here.

Pre-rendering on LOTUS sidesteps that limit entirely, since the frames are
drawn on compute nodes rather than in a worker. For it to work the server
must be somewhere that can submit to the cluster (a JASMIN sci machine), and
the webapp directory and figure cache must be on a filesystem the compute
nodes mount — home and the group workspaces both are.

The app only ever opens the index read-only and only serves file paths that are
recorded in it. Nothing from a request reaches the generated sbatch script:
the frame list goes into a JSON file the task reads, and every value
substituted into the script comes from the server's own configuration.

## Notes on the data tree

A few things the indexer has to cope with, which are worth knowing if you
extend it:

- Processing level comes from the **directory**, not the filename: files under
  both `kasbex/L1/` and `kasbex/L1c/` are named `..._l1_...`, so trusting the
  filename would merge two distinct product sets. The filename's own level is
  kept separately and shown on the scan page when the two disagree.
- WOEST has an extra sub-period level, `L1/<date>/{iop,sop,other}/`.
- `prev/`, `recent/`, `discard/` and `temp/` hold superseded copies. These are
  indexed but hidden unless "include superseded copies" is ticked in search.
- KASBEX has processing variants in `woest-like-az-adjust/` and
  `woest-like-offset/` subdirectories; these appear in the Variant column.
- The CEDA archive's own filenames end in a scan token with no separator in
  some cases (`6740-00101fix-dop`), so `scanner._CHILBOLTON_SUFFIX_RE`
  *searches* for the token rather than matching a split field. The `ref`/`dop`
  half of a pre-2005 pair is recorded as the stream, which keeps the two out
  of each other's time series.
- `/badc/ncas-cao` contains a duplicated `v1.0.1/v1.0.1/` subtree; the inner
  copy is indexed as superseded.
- Several filename conventions coexist, including a legacy
  `radar-camra_<YYYYMMDDHHMMSS>_<scan>-raw_<scan>.nc` form. `naming.py` locates
  the timestamp and then classifies the remaining tokens by shape rather than
  by position, so new variants usually parse without changes.
