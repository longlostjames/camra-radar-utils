/* Time slider for the scan page.
 *
 * Steps through the scans of one series - same campaign, day, scan type,
 * processing level, period, variant and version - swapping the rendered image
 * in place rather than reloading the page, so the chosen fields, sweep and QC
 * threshold are kept.
 *
 * Rendering a frame server-side takes a second or two the first time and is
 * then cached, so playback is slow on the first pass and quick afterwards.
 * Neighbouring frames are prefetched to hide some of that cost, and playback
 * waits for each frame rather than queueing requests.
 */
(function () {
  "use strict";

  var pane = document.getElementById("render-pane");
  var img = document.getElementById("render-img");
  if (!pane || !img) return;

  /* The slider is only present when the series has more than one scan. The
     live controls, theme handling and pre-render button must work either
     way, so a lone scan becomes a one-frame series. */
  var root = document.getElementById("time-slider");
  var frames = [];
  var position = 0;

  if (root) {
    try {
      frames = JSON.parse(root.dataset.frames || "[]");
    } catch (err) {
      frames = [];
    }
    position = parseInt(root.dataset.position, 10);
    if (isNaN(position) || position < 0) position = 0;
  }
  if (!frames.length) {
    frames = [{
      id: parseInt(pane.dataset.scanId, 10),
      time_fmt: pane.dataset.scanTime || "",
    }];
    position = 0;
  }

  /* Every frame of the series, before any angle filter. `frames` is the
     view the slider actually steps through, which is the same list until
     an angle is being followed. */
  var allFrames = frames.slice();

  var baseQuery = pane.dataset.query || "";
  var renderBase = pane.dataset.renderBase;
  var scanBase = pane.dataset.scanBase;

  /* The render query is rebuilt from the live controls rather than fixed at
     page load, so changing fields, sweep, QC or theme re-renders in place
     instead of reloading the page. */
  var controls = document.getElementById("render-controls");

  function currentTheme() {
    return (window.camraTheme && window.camraTheme()) || "light";
  }

  /* Preferred panel order, so ticking boxes in any order still lays the
     figure out as DBZ_H / VEL_HV / ZDR / LDR rather than alphabetically. */
  var fieldOrder = (pane.dataset.fieldOrder || "").split(",").filter(Boolean);

  function orderFields(names) {
    return names.slice().sort(function (a, b) {
      var ia = fieldOrder.indexOf(a), ib = fieldOrder.indexOf(b);
      if (ia === -1 && ib === -1) return a < b ? -1 : a > b ? 1 : 0;
      if (ia === -1) return 1;
      if (ib === -1) return -1;
      return ia - ib;
    });
  }

  /* Current zoom window in kilometres, or null for the full view. Carried in
     the render query, so it survives stepping through the series, changing
     fields, the theme and a page reload. */
  var zoom = null;

  try {
    zoom = JSON.parse(pane.dataset.zoom || "null");
  } catch (err) {
    zoom = null;
  }

  /* The point last clicked, in kilometres on the panel's own axes, or
     null. Only ever set from a click that landed inside a panel, and read
     by buildQuery to ask the server for the ray nearest it. Seeded from
     the page's own URL so that a shared or reloaded ray link keeps its
     ray through the first reload. */
  var ray = null;
  try {
    var seeded = new URLSearchParams(window.location.search);
    if (seeded.has("rayx") && seeded.has("rayy")) {
      ray = { x: +seeded.get("rayx"), y: +seeded.get("rayy") };
      if (!isFinite(ray.x) || !isFinite(ray.y)) ray = null;
    }
  } catch (err) {
    ray = null;
  }

  /* The ray addressed by angle, in degrees, or null when the ray is the
     one nearest the clicked point instead. Ray playback sets this; a
     fresh click clears it. Seeded from the URL so a shared link to one
     ray comes back to that ray. */
  var rayAngle = null;
  try {
    var ra = new URLSearchParams(window.location.search);
    if (ra.has("rayangle")) {
      rayAngle = +ra.get("rayangle");
      if (!isFinite(rayAngle)) rayAngle = null;
    }
  } catch (err) {
    rayAngle = null;
  }

  /* Where the drawn ray sits in its sweep, from the last geometry fetch:
     {index, angle, axis, count, min, max}. Null until one arrives. */
  var rayAt = null;

  /* The interval selected on the antenna-angle strip, in seconds from the
     first ray of the sweep, or null for the whole sweep. */
  var rayWindow = null;
  try {
    var rw = new URLSearchParams(window.location.search);
    if (rw.has("rayfrom") && rw.has("rayto")) {
      rayWindow = { from: +rw.get("rayfrom"), to: +rw.get("rayto") };
      if (!isFinite(rayWindow.from) || !isFinite(rayWindow.to)) rayWindow = null;
    }
  } catch (err) {
    rayWindow = null;
  }

  function zoomParams() {
    if (!zoom) return [];
    // Only the bounds actually set: a ray view zooms along range alone, and
    // sending "ymin=undefined" for the half it does not use would make two
    // cache keys out of one window.
    return ["xmin", "xmax", "ymin", "ymax"].filter(function (k) {
      return zoom[k] !== undefined && zoom[k] !== null;
    }).map(function (k) {
      return k + "=" + zoom[k];
    });
  }

  /* Which way the figure is drawn: "scan" (its own geometry), "trange"
     (time against range for the selected sweep) or "trange-file" (the same
     for every ray in the file). */
  function currentView() {
    var select = controls && controls.querySelector('[name="view"]');
    return select && select.value ? select.value : "scan";
  }

  /* Controls that do nothing in the view now showing are taken away rather
     than left to be operated with no effect: a base map, because a
     time-range panel is not a map, and the sweep axis in the whole-file
     view, which draws every sweep at once. */
  function syncViewControls() {
    var view = currentView();
    var mapField = document.getElementById("map-field");
    if (mapField) mapField.hidden = view !== "scan";
    // Ray draw order likewise: a time-range panel plots against time, so
    // there is no angle to sort the rays by.
    var angleOrderField = document.getElementById("angleorder-field");
    if (angleOrderField) angleOrderField.hidden = view !== "scan";
    // Equal axes likewise: the x axis of a time-range panel is time, and
    // a kilometre of height against a minute has no common scale.
    var equalAxesField = document.getElementById("equalaxes-field");
    if (equalAxesField) equalAxesField.hidden = view !== "scan";
    // Ray playback belongs to the single-ray view and nowhere else.
    if (rayPlayBtn) {
      rayPlayBtn.hidden = view !== "ray";
      if (view !== "ray") setRayPlaying(false);
    }
    var picker = document.getElementById("sweep-picker");
    if (picker) {
      var off = view === "trange-file";
      picker.querySelectorAll("input, button").forEach(function (el) {
        el.disabled = off;
      });
    }
  }

  function buildQuery() {
    if (!controls) {
      return [baseQuery, "theme=" + currentTheme()]
        .concat(zoomParams()).join("&");
    }
    var chosen = [];
    controls.querySelectorAll('input[name="field"]:checked').forEach(
      function (cb) { chosen.push(cb.value); }
    );
    if (!chosen.length) chosen = ["DBZ_H"];
    var parts = orderFields(chosen).map(function (name) {
      return "field=" + encodeURIComponent(name);
    });
    // Document-wide, not within the form: the multi-sweep slider sits in
    // the navigator panel alongside the time row, tied back to the form by
    // its `form=` attribute rather than by containment.
    var sweep = document.querySelector('[name="sweep"]');
    var qc = controls.querySelector('[name="qc"]');
    parts.push("sweep=" + (sweep && sweep.value !== "" ? sweep.value : "0"));
    parts.push("qc=" + (qc && qc.value !== "" ? qc.value : "7"));
    parts.push("theme=" + currentTheme());
    // Omitted when off, which is the server's default too, so the common
    // case keeps the short URLs and the cache keys it had before. Omitted
    // in a time-range view as well, where the server would ignore it: the
    // same figure under two URLs costs a second fetch for nothing.
    var view = currentView();
    var map = controls.querySelector('[name="map"]');
    if (view === "scan" && map && map.value && map.value !== "off") {
      parts.push("map=" + encodeURIComponent(map.value));
    }
    // Same again: "scan" is the server's default, so the ordinary case
    // keeps the URLs and cache keys it had before this control existed.
    if (view !== "scan") {
      parts.push("view=" + encodeURIComponent(view));
    }
    var angles = controls.querySelector('[name="angles"]');
    if (angles && angles.checked) parts.push("angles=1");
    // Same convention as the others: only sent when on, so the ordinary
    // case keeps the short URLs it had before this control existed. The
    // server ignores it in a time-range view, where the rays are plotted
    // against time and there is no angle to sort them by.
    var angleOrder = controls.querySelector('[name="angleorder"]');
    if (view === "scan" && angleOrder && angleOrder.checked) {
      parts.push("angleorder=1");
    }
    var equalAxes = controls.querySelector('[name="equalaxes"]');
    if (view === "scan" && equalAxes && equalAxes.checked) {
      parts.push("equalaxes=1");
    }
    // The clicked point travels with the request in both directions: the
    // ray view needs it to choose a ray, and the scan view keeps it so that
    // switching back and forth returns to the same ray rather than losing
    // it. The server does the picking - inverting a click on an RHI panel
    // back to an elevation needs the 4/3 earth model it was drawn with.
    if (view === "ray" && rayAngle !== null) {
      // The angle wins: playback steps it, and sending the stale click
      // alongside would only widen the cache key for the same picture.
      parts.push("rayangle=" + rayAngle);
    } else if (ray && view === "ray") {
      parts.push("rayx=" + ray.x + "&rayy=" + ray.y);
    }
    // Narrows the rays the panels are drawn from. Sent in every view:
    // each of them draws a different picture from a different set of rays.
    if (rayWindow) {
      parts.push("rayfrom=" + rayWindow.from + "&rayto=" + rayWindow.to);
    }
    // The sweep number stays in the query as the fallback for a frame that
    // has no sweep at this angle; the server prefers the angle when it can
    // match it.
    if (lockAngle !== null && lockAngle !== undefined) {
      parts.push("lock=" + encodeURIComponent(lockAngle));
      if (lockAxis) parts.push("lockaxis=" + encodeURIComponent(lockAxis));
    }
    return parts.concat(zoomParams()).join("&");
  }

  var query = buildQuery();

  // These live inside #time-slider, which is absent for a one-scan series.
  // Looked up *within* it, not document-wide: the sweep row has a play
  // button of its own with the same class for the same styling, and it sits
  // earlier in the document - so an unscoped querySelector would hand the
  // time row the sweep button.
  var sliderRoot = document.getElementById("time-slider");
  var slider = sliderRoot ? sliderRoot.querySelector(".slider") : null;
  var playBtn = sliderRoot ? sliderRoot.querySelector(".btn-play") : null;
  var playLabel = sliderRoot ? sliderRoot.querySelector(".play-label") : null;
  // Shared by both axes: only one of them can be playing at a time.
  var speedSelect = document.getElementById("nav-speed");
  var loopToggle = document.getElementById("nav-loop");

  /* Whether playback should start again at the end. Read at the moment the
     end is reached rather than when Play was pressed, so ticking Loop
     mid-run takes effect on this pass. */
  function looping() {
    return !!(loopToggle && loopToggle.checked);
  }
  var timeOut = document.querySelector(".frame-time");
  var indexOut = document.querySelector(".frame-index");
  var spinner = document.querySelector(".render-spinner");
  var frame = document.querySelector(".render-frame");

  //: How far ahead to look when the lane is otherwise idle.
  var PREFETCH = 3;
  var playing = false;
  var playTimer = null;
  // Assigned for real further down when the page has a sweep picker. A
  // no-op stub here so reload() can stop sweep playback without knowing
  // whether this file has more than one sweep - and declared at function
  // scope because the file is strict, where a function declaration inside
  // the `if (sweepPicker)` block would not be visible out here.
  var setSweepPlaying = function () {};

  /* The angle the time axis follows, rather than a sweep number.

     Files in one series do not all hold the same sweeps. A WOEST RHI volume
     normally holds 20 azimuths, but 2023-06-13 13:41 holds 18 - 44 and 60
     degrees are missing - so from that frame on, sweep 2 is 80 degrees
     where it had been 44. Stepping by number therefore swings the animation
     onto a different azimuth halfway through. Sending the angle instead
     lets the server pick whichever sweep of the next file actually points
     that way; see resolve_sweep() in plotting.py.

     Set only by the things the user drives - the sweep slider, its step
     buttons, sweep playback - never by arriving at a new frame, or it would
     drift onto whatever the new file happened to have. */
  var lockAngle = null;
  var lockAxis = "";

  // Assigned for real when the page has a sweep picker, the same stub
  // pattern as setSweepPlaying above: the sweep state lives in that block.
  var refreshSweepRow = function () {};
  var currentSweep = function () { return 0; };
  var applySweepLock = function (q) { return q; };

  function lockTerms() {
    if (lockAngle === null || lockAngle === undefined) return "";
    return "&lock=" + encodeURIComponent(lockAngle)
      + (lockAxis ? "&lockaxis=" + encodeURIComponent(lockAxis) : "");
  }

  /* --------------------------------------------------------------------
     Stepping along time through one angle only.

     Picking the nearest sweep is not enough on its own, because some
     frames have no sweep at the angle at all. Following 331 degrees
     through 2023-06-12 used to land on 80 degrees at 08:34, where the
     volume holds only six sweeps and none of them points that way - the
     fallback to a sweep *number* lands somewhere unrelated. So frames
     without the angle are dropped from the time axis rather than shown
     pointing elsewhere.

     The whole series is resolved in one request when the lock changes,
     not per frame, so playback never waits on a round trip.
     -------------------------------------------------------------------- */
  var frameFilterKey = null;
  var frameFilterTimer = null;
  var navNote = document.getElementById("nav-series-note");
  var navNoteBase = navNote ? navNote.textContent : "";

  function describeFilter(kept, total) {
    if (!navNote) return;
    if (kept === null || kept >= total) {
      navNote.textContent = navNoteBase;
      return;
    }
    navNote.textContent = navNoteBase.replace(/\s*$/, "")
      + " Following " + (lockAxis || "az") + " " + lockAngle
      + "\u00b0: " + kept + " of " + total
      + " scans have that sweep, the rest are skipped.";
  }

  function applyFrameFilter(list) {
    var wanted = Object.create(null);
    var kept = 0;
    (list || []).forEach(function (f) {
      if (f.matched) { wanted[f.id] = true; kept++; }
    });
    var currentId = frames.length ? frames[position].id : null;
    var next = (kept > 1)
      ? allFrames.filter(function (f) { return wanted[f.id]; })
      : allFrames.slice();
    // The frame on screen always survives: the angle came from it. This
    // only matters if the server and the page disagree, in which case
    // dropping what the user is looking at would be the worse answer.
    if (currentId !== null && !next.some(function (f) {
          return f.id === currentId; })) {
      next = allFrames.slice();
    }
    frames = next;
    position = 0;
    for (var i = 0; i < frames.length; i++) {
      if (frames[i].id === currentId) { position = i; break; }
    }
    if (slider) slider.max = Math.max(0, frames.length - 1);
    updateReadout(position);
    describeFilter(kept > 1 ? frames.length : null, allFrames.length);
  }

  function refreshFrameFilter() {
    var key = lockTerms();
    if (key === frameFilterKey) return;
    frameFilterKey = key;
    if (!key || allFrames.length < 2) {
      applyFrameFilter(null);
      return;
    }
    var id = frames.length ? frames[position].id : null;
    if (id === null) return;
    fetch("/series/" + id + "/angles.json?" + key.replace(/^&/, ""),
          { headers: { Accept: "application/json" } })
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        // Ignore an answer for a lock that has since moved on.
        if (!d || key !== frameFilterKey) return;
        applyFrameFilter(d.applied ? d.frames : null);
      })
      .catch(function () { /* leave every frame in place */ });
  }

  function scheduleFrameFilter() {
    clearTimeout(frameFilterTimer);
    frameFilterTimer = setTimeout(refreshFrameFilter, 250);
  }
  /* Keyed by URL, not by frame index, and deliberately never cleared.

     A URL already fetched is in the *browser's* cache, and that does not
     stop being true because the sweep changed - whereas an index-keyed map
     has to be thrown away whenever the query does, which is every single
     sweep step. That is what made stepping back over sweeps you had just
     looked at show the spinner and re-request them. The key is the same
     thing the browser keys on, so the two cannot disagree. */
  var cache = Object.create(null);        // url -> true once loaded
  var failedFrames = Object.create(null); // url -> true if it will not load

  function frameUrl(i) {
    return renderBase + "/" + frames[i].id + ".png?" + query;
  }

  /* The render query with a different sweep, for prefetching along the
     sweep axis. buildQuery always emits exactly one sweep= term. */
  function queryForSweep(n) {
    // Both terms, not just the sweep: this has to produce exactly the URL
    // buildQuery will emit once the user actually reaches sweep n, or the
    // figure prefetched for it is cached under a name nothing asks for.
    return applySweepLock(
      query.replace(/(^|&)sweep=\d+/, "$1sweep=" + n), n);
  }

  /* --------------------------------------------------------------------
     One render at a time.

     The server renders sequentially behind a single lock, so firing a
     request at every slider movement does not make anything arrive
     sooner - it puts the frame the user is looking at behind a queue of
     frames they have already scrubbed past. A 17-frame drag used to issue
     a dozen renders and leave the picture frozen for ten seconds.

     So there is one request in flight at a time, and one slot for "what is
     wanted next" that later positions overwrite. A drag of any length
     costs two renders: the one already running, and wherever the user
     stopped.
     -------------------------------------------------------------------- */

  var inFlight = null;       // index being loaded, or null when the lane is free
  var inFlightDone = [];     // callbacks waiting on the load in flight
  var wanted = null;         // index to load as soon as it is
  var wantedDone = null;     // callback belonging to `wanted`
  var laneGen = 0;           // bumped when the render query changes
  var scrubbing = false;
  var scrubSettle = null;

  function paint(i) {
    var url = frameUrl(i);
    if (img.getAttribute("src") !== url) img.src = url;
  }

  /* Nothing more to wait for on this frame: either it is in the browser
     cache or we know it cannot be rendered. */
  function isReady(i) {
    var url = frameUrl(i);
    return !!(cache[url] || failedFrames[url]);
  }

  /* How long frames have lately taken to arrive.

     This decides whether scrubbing has to be throttled at all. A series
     already in the server's figure cache - pre-rendered, or simply
     visited before - comes back in tens of milliseconds, and holding
     those back would make a warm series scrub worse than it needs to.
     A series being rendered from scratch takes seconds, and there
     throttling is the whole point. Rather than guess which it is, measure
     it. */
  var CHEAP_MS = 250;
  var loadMs = null;             // rolling estimate, null until known

  function noteLoadTime(ms) {
    loadMs = loadMs === null ? ms : loadMs * 0.6 + ms * 0.4;
  }

  function framesAreCheap() { return loadMs !== null && loadMs < CHEAP_MS; }

  function load(i, onDone, background) {
    var gen = laneGen;
    var url = frameUrl(i);
    var started = Date.now();
    inFlight = i;
    inFlightDone = onDone ? [onDone] : [];
    if (!background) setBusy(true);
    var loader = new Image();
    loader.onload = function () {
      // Recorded before the staleness check: the browser has this URL
      // whether or not we still want to paint it, and the whole point of
      // keying on the URL is that going back to it later is free.
      cache[url] = true;
      if (gen !== laneGen) return;      // the query changed; this is stale
      noteLoadTime(Date.now() - started);
      finished(i, onDone, true);
    };
    loader.onerror = function () {
      // Remember it: otherwise the idle path would ask for the same
      // broken frame again the moment the lane cleared, for ever.
      failedFrames[url] = true;
      if (gen !== laneGen) return;
      finished(i, onDone, false);
    };
    loader.src = url;
  }

  function finished(i, onDone, ok) {
    inFlight = null;
    var waiting = inFlightDone;
    inFlightDone = [];
    if (i === position) { paint(i); setBusy(false); }
    // Everyone who asked for this frame while it was loading, not just the
    // caller that started it. Playback waits on its callback, so dropping
    // one leaves it stuck for ever.
    for (var k = 0; k < waiting.length; k++) waiting[k](ok);
    settle();
  }

  /* Decide what the free lane should do next.

     Mid-drag, hold off briefly before committing it to an uncached frame:
     while the slider is still moving, that frame is one the user is
     already scrolling past, and rendering it only delays the one they
     stop on. A short pause - or letting go - releases the lane at once. */
  function settle() {
    if (inFlight !== null) return;
    if (scrubbing && wanted !== null && !isReady(wanted)
        && !framesAreCheap()) {
      clearTimeout(scrubSettle);
      scrubSettle = setTimeout(forceSettle, 150);
      return;
    }
    forceSettle();
  }

  function forceSettle() {
    if (inFlight !== null) return;

    var next = wanted;
    var onDone = wantedDone;
    wanted = wantedDone = null;
    if (next === null) next = position;

    if (!isReady(next)) {
      load(next, onDone);
      return;
    }
    if (next === position) { paint(next); setBusy(false); }
    if (onDone) onDone(!failedFrames[next]);
    prefetchNext();
  }

  function request(i, onDone) {
    if (isReady(i)) {
      if (i === position) { paint(i); setBusy(false); }
      if (onDone) onDone(!failedFrames[i]);
      if (inFlight === null) prefetchNext();
      return;
    }
    if (inFlight === i) {
      // Already on its way - most likely a prefetch started it. Wait on
      // that load rather than starting a second one or, worse, returning
      // without ever answering the caller.
      if (onDone) inFlightDone.push(onDone);
      if (i === position) setBusy(true);
      return;
    }
    // A position the user has already left: tell whoever was waiting on it
    // so they are not left hanging, then forget it.
    if (wantedDone) wantedDone(false);
    wanted = i;
    wantedDone = onDone;
    setBusy(true);
    settle();
  }

  /* Look ahead one frame at a time, through the same lane and only when
     nothing is waiting on it, so prefetching can never delay the frame on
     screen. Not while the slider is being dragged: there the next thing
     asked for is wherever the user lets go, not the next frame along. */
  function prefetchNext() {
    if (scrubbing || inFlight !== null || wanted !== null) return;
    prefetchSweeps();
    for (var d = 1; d <= PREFETCH; d++) {
      var ahead = position + d;         // playback runs forwards
      if (ahead < frames.length && !isReady(ahead)) {
        load(ahead, null, true);
        return;
      }
    }
    var back = position - 1;
    if (back >= 0 && !isReady(back)) load(back, null, true);
  }

  /* Look ahead along the *sweep* axis as well as the time axis.

     Without this, every sweep step paid a full round trip even when the
     volume had been pre-rendered: the figure was on the server's disk, but
     the browser had never seen that URL. On localhost that is 40 ms and
     easy to miss; through an SSH tunnel, with a 225 kB PNG, it is the
     difference between stepping and waiting - and it looks exactly like
     the server re-rendering each sweep.

     These run outside the single-frame lane, so they must never cause a
     render. Only sweeps the server says it already holds are fetched, and
     a cache hit returns from `_render_cached` *before* it takes the render
     lock - so a prefetch cannot get in front of whatever the user asks for
     next. The list comes from the server rather than from timings: on a
     slow link a cached figure takes a few hundred milliseconds too, so
     "that came back quickly" measures the network, not the cache. Gating
     on a timing threshold turned the prefetch off at exactly the latency
     where it was worth the most. */
  var SWEEP_PREFETCH = 3;
  var sweepsReady = null;        // set of sweeps the server has cached
  var sweepsReadyFor = null;     // the query that list belongs to

  function prefetchSweeps() {
    if (!sweepInput) return;
    if (sweepsReadyFor !== query) {
      refreshCachedSweeps();
      return;
    }
    var current = parseInt(sweepInput.value, 10) || 0;
    var last = parseInt(sweepInput.max, 10) || 0;
    var order = [];
    for (var d = 1; d <= SWEEP_PREFETCH; d++) {
      order.push(current + d, current - d);   // forwards first: playback does
    }
    for (var k = 0; k < order.length; k++) {
      var n = order[k];
      if (n < 0 || n > last || !sweepsReady[n]) continue;
      var url = renderBase + "/" + frames[position].id + ".png?"
                + queryForSweep(n);
      if (cache[url] || failedFrames[url]) continue;
      warm(url);
    }
  }

  /* Asked once per set of render settings, and again when a pre-render
     finishes, since that is when the answer changes wholesale. */
  var cachedSweepsPending = false;

  function refreshCachedSweeps() {
    if (cachedSweepsPending || !sweepInput) return;
    cachedSweepsPending = true;
    var asked = query;
    fetch(renderBase + "/" + frames[position].id + "/cached.json?" + query)
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        cachedSweepsPending = false;
        if (!d || asked !== query) return;
        sweepsReady = Object.create(null);
        (d.sweeps || []).forEach(function (n) { sweepsReady[n] = true; });
        sweepsReadyFor = query;
        prefetchSweeps();
      })
      .catch(function () { cachedSweepsPending = false; });
  }

  function warm(url) {
    var loader = new Image();
    loader.onload = function () { cache[url] = true; };
    loader.onerror = function () { failedFrames[url] = true; };
    loader.src = url;
  }

  function setBusy(busy) {
    if (spinner) spinner.hidden = !busy;
    if (frame) frame.classList.toggle("is-loading", busy);
  }

  function updateReadout(i) {
    if (timeOut) timeOut.textContent = frames[i].time_fmt;
    if (indexOut) indexOut.textContent = (i + 1) + " / " + frames.length;
    if (slider && String(slider.value) !== String(i)) slider.value = i;
  }

  /* Keep the address bar on the scan actually shown, so a reload or a shared
     link lands on the same frame with the same render settings. */
  function updateHistory(i) {
    if (!scanBase || !window.history || !window.history.replaceState) return;
    var url = scanBase + "/" + frames[i].id;
    if (query) url += "?" + query;
    window.history.replaceState({ position: i }, "", url);
  }

  /* --------------------------------------------------------------------
     Keep the rest of the page in step with the frame on screen. Without
     this the heading, file details, geometry and quicklooks would still
     describe the scan the page was opened on, which is actively
     misleading once the slider has moved.
     -------------------------------------------------------------------- */

  var metaToken = 0;
  var metaCache = Object.create(null);

  function text(el, value) { if (el) el.textContent = value; }

  function applyMeta(d) {
    // Before anything else: this frame's own sweeps, and which of them the
    // followed angle landed on. Carrying the opening file's sweep list
    // across would make the readout describe a sweep that is not on screen.
    refreshSweepRow(d.sweeps, d.sweep_resolved, d.sweep_matched);

    text(document.getElementById("scan-heading"),
         d.date_fmt + " " + d.time_fmt + "Z");
    text(document.getElementById("crumb-time"), d.time_fmt);
    text(document.getElementById("series-line"),
         (d.series_position + 1) + " of " + d.series_count);

    var dl = document.getElementById("file-panel");
    if (dl) {
      dl.querySelectorAll("[data-f]").forEach(function (dd) {
        var key = dd.dataset.f;
        var value = d[key];
        var has = value !== null && value !== undefined && value !== "";
        if (key === "file_level") has = has && value !== d.level;
        var dt = dl.querySelector('[data-row="' + key + '"]');
        if (dt) { dt.hidden = !has; dd.hidden = !has; }
        if (has) dd.textContent = (dd.dataset.prefix || "") + value;
      });
    }

    var dl2 = document.getElementById("download-link");
    if (dl2) dl2.href = dl2.href.replace(/\/\d+$/, "/" + d.id);

    renderGeometry(d);
    renderQuicklooks(d);
  }

  function row(label, value) {
    return "<dt>" + label + "</dt><dd>" + value + "</dd>";
  }

  function renderGeometry(d) {
    var panel = document.getElementById("geometry-panel");
    if (!panel) return;
    if (d.n_sweeps === null || d.n_sweeps === undefined) {
      panel.innerHTML = '<p class="muted" style="font-size:13.5px">' +
        "Not deep-scanned for this file.</p>";
      return;
    }
    var html = row("Sweeps", d.n_sweeps) + row("Rays", d.n_rays) +
               row("Gates", d.n_gates);
    if (d.range_max_km) html += row("Max range", d.range_max_km.toFixed(1) + " km");
    if (d.duration_s) html += row("Duration", d.duration_s.toFixed(1) + " s");
    if (d.fixed_angle_list && d.fixed_angle_list.length) {
      html += row("Fixed angles", d.fixed_angle_list.join(", "));
    }
    if (d.azimuth_min !== null && d.azimuth_min !== undefined) {
      html += row("Azimuth", d.azimuth_min.toFixed(2) + " to " +
                             d.azimuth_max.toFixed(2) + "°");
    }
    if (d.elevation_min !== null && d.elevation_min !== undefined) {
      html += row("Elevation", d.elevation_min.toFixed(2) + " to " +
                               d.elevation_max.toFixed(2) + "°");
    }
    if (d.time_start) html += row("Start", d.time_start);
    if (d.time_end) html += row("End", d.time_end);
    panel.innerHTML = '<dl class="kv">' + html + "</dl>";
  }

  function renderQuicklooks(d) {
    var section = document.getElementById("quicklook-section");
    var gallery = document.getElementById("quicklook-gallery");
    var count = document.getElementById("quicklook-count");
    if (!section || !gallery) return;

    var images = d.quicklooks || [];
    section.hidden = images.length === 0;
    if (count) count.textContent = images.length;
    if (!images.length) { gallery.innerHTML = ""; return; }

    gallery.innerHTML = images.map(function (q) {
      var caption = [];
      if (q.angle !== null && q.angle !== undefined) {
        caption.push((q.angle_kind || "") + q.angle + "°");
      }
      if (q.sweep !== null && q.sweep !== undefined) caption.push("sweep " + q.sweep);
      if (q.qc_threshold !== null && q.qc_threshold !== undefined) {
        caption.push("qc" + q.qc_threshold);
      }
      if (q.layout) caption.push(q.layout);
      return '<a class="thumb" href="' + q.url + '" target="_blank">' +
             '<img loading="lazy" src="' + q.url + '" alt="Stored quicklook">' +
             '<div class="cap">' + caption.join(" · ") + "</div></a>";
    }).join("");
  }

  /* Scrubbing crosses a lot of frames. Panels for one already fetched go
     up at once; for a new one, wait for the drag to pause rather than
     spending a request on every frame passed over - those requests
     compete with the render for the browser's connections to the host. */
  var metaTimer = null;

  function syncMetaSoon(i) {
    clearTimeout(metaTimer);
    if (metaCache[frames[i].id + "|" + lockTerms()]) { syncMeta(i); return; }
    metaTimer = setTimeout(function () { syncMeta(i); }, 150);
  }

  function syncMeta(i) {
    var id = frames[i].id;
    var token = ++metaToken;
    // Keyed by the lock as well as the file, because the answer includes
    // which sweep that angle resolved to in this file - cache it by id
    // alone and the sweep row would be restored from a different lock.
    var key = id + "|" + lockTerms();
    if (metaCache[key]) { applyMeta(metaCache[key]); return; }
    fetch("/api/scan/" + id + "?sweep=" + currentSweep() + lockTerms(),
          { headers: { Accept: "application/json" } })
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        if (!d) return;
        metaCache[key] = d;
        if (token === metaToken) applyMeta(d);   // ignore stale responses
      })
      .catch(function () { /* leave the panels as they are */ });
  }

  function show(i, onDone) {
    if (i < 0 || i >= frames.length) {
      if (onDone) onDone(false);
      return;
    }
    position = i;
    updateReadout(i);
    updateHistory(i);
    syncMetaSoon(i);
    request(i, onDone);
  }

  function step(delta) {
    var next = position + delta;
    if (next < 0) next = 0;
    if (next > frames.length - 1) next = frames.length - 1;
    if (next !== position) show(next);
  }

  function setPlaying(on) {
    playing = on;
    if (playLabel) {
      playLabel.innerHTML = on ? "&#10073;&#10073; Pause" : "&#9654; Play";
    }
    if (playBtn) playBtn.classList.toggle("btn-primary", on);
    if (!on) {
      clearTimeout(playTimer);
      playTimer = null;
    }
  }

  function schedulePlay() {
    if (!playing) return;
    var delay = parseInt(speedSelect ? speedSelect.value : "500", 10) || 0;
    playTimer = setTimeout(advance, delay);
  }

  function advance() {
    if (!playing) return;
    if (position >= frames.length - 1) {   // the end of the day
      // A one-frame series has nothing to loop through, and wrapping it
      // would re-request the same figure for ever, so it still stops.
      if (!looping() || frames.length < 2) {
        setPlaying(false);
        return;
      }
      show(0, schedulePlay);
      return;
    }
    show(position + 1, schedulePlay);
  }

  /* --------------------------------------------------------------------
     Ray playback: step through the rays of the sweep now drawn.

     A fixed angular step rather than one ray per frame. A CAMRa sweep
     holds anywhere between about 65 and 700 rays over much the same few
     degrees, so stepping by index would run for ten times as long on one
     sweep as on another and, at 0.02 degrees apart, show ten frames that
     look identical. A quarter of a degree covers any of them in a similar
     number of frames and at the same angular rate on screen.

     The time axis keeps its own Play, which steps scans while holding the
     angle: the two answer different questions, so neither replaces the
     other, and starting one stops the other because they would fight over
     the single render lane.
     -------------------------------------------------------------------- */
  var RAY_STEP_DEG = 0.25;
  var rayPlayBtn = document.getElementById("ray-play");
  var rayPlayLabel = document.getElementById("ray-play-label");
  var rayPlaying = false;
  var rayTimer = null;

  function setRayPlaying(on) {
    rayPlaying = on;
    if (rayPlayLabel) {
      rayPlayLabel.innerHTML = on ? "&#10073;&#10073; Rays" : "&#9654; Rays";
    }
    if (rayPlayBtn) rayPlayBtn.classList.toggle("btn-primary", on);
    if (!on) {
      clearTimeout(rayTimer);
      rayTimer = null;
    }
  }

  function rayAdvance() {
    if (!rayPlaying) return;
    if (!rayAt) { setRayPlaying(false); return; }
    var span = rayAt.max - rayAt.min;
    if (!(span > 0)) { setRayPlaying(false); return; }   // a parked antenna

    var next = (rayAngle === null ? rayAt.angle : rayAngle) + RAY_STEP_DEG;
    if (next > rayAt.max) {
      if (!looping()) { setRayPlaying(false); return; }
      next = rayAt.min;
    }
    rayAngle = +next.toFixed(4);
    // applyQuery, not reload: reload stops playback, including this.
    applyQuery(function () {
      if (!rayPlaying) return;
      var delay = parseInt(speedSelect ? speedSelect.value : "500", 10) || 0;
      rayTimer = setTimeout(rayAdvance, delay);
    });
  }

  if (rayPlayBtn) {
    rayPlayBtn.addEventListener("click", function () {
      if (rayPlaying) { setRayPlaying(false); return; }
      // One render lane: the other two axes have to yield.
      setPlaying(false);
      setSweepPlaying(false);
      // Starting from the top of the sweep when the current ray is
      // already at the end, so the button always does something.
      if (rayAt && rayAngle !== null && rayAngle >= rayAt.max) {
        rayAngle = rayAt.min;
      }
      setRayPlaying(true);
      rayAdvance();
    });
  }

  /* Live scrubbing.

     Every movement is acted on at once. There is no debounce any more,
     because there is nothing left to protect against: a position the user
     has already left simply replaces the one waiting for the lane, so
     moving the slider quickly costs nothing. Cached frames therefore
     appear as fast as they can be painted. */
  var scrubEnd = null;

  if (slider) {
    slider.addEventListener("input", function () {
      setPlaying(false);
      scrubbing = true;
      // "change" is the reliable end-of-drag signal, but it does not fire
      // on every browser or input device, so time out as well.
      clearTimeout(scrubEnd);
      scrubEnd = setTimeout(function () { scrubbing = false; settle(); }, 400);
      show(parseInt(slider.value, 10));
    });
    slider.addEventListener("change", function () {
      clearTimeout(scrubEnd);
      clearTimeout(scrubSettle);
      scrubbing = false;
      show(parseInt(slider.value, 10));
    });
  }

  /* Changing fields / sweep / QC re-renders the current frame in place. The
     cache is per-parameter-set, so it is dropped when the query changes.

     Split in two because sweep playback drives the same path: it needs to
     know when the new sweep is actually on screen before scheduling the
     next, and it must not stop itself the way a user-initiated change does.
     `reload` is the user-facing one; `applyQuery` is the mechanism. */
  function applyQuery(onDone) {
    var next = buildQuery();
    if (next === query) {
      if (onDone) onDone(true);
      return;
    }
    query = next;
    // `cache` and `failedFrames` are *not* cleared: they are keyed by URL,
    // so entries for the old query simply stop being looked up, and the
    // ones for a query we come back to - every sweep step is a return to a
    // previous query - are still there and still true.
    // Anything in flight belongs to the old query. Bumping the generation
    // makes its result be ignored, and freeing the lane here means the new
    // frame does not have to wait for a render nobody wants any more.
    laneGen++;
    inFlight = null;
    inFlightDone = [];
    wanted = wantedDone = null;
    show(position, onDone);
    ensureGeometry();     // panel layout moves with the render parameters
  }

  function reload() {
    setPlaying(false);          // nothing is left waiting on a callback
    setSweepPlaying(false);
    setRayPlaying(false);
    applyQuery(null);
  }

  if (controls) {
    syncViewControls();
    controls.addEventListener("change", function (event) {
      if (event.target.matches('[name="view"]')) {
        // A zoom window is in the axes' own units - kilometres in a scan
        // view, seconds from the first ray along a time axis - so one
        // dragged on one view is meaningless on the other, and applying it
        // anyway would land the user on an empty panel with no indication
        // of why.
        zoom = null;
        if (zoomReset) zoomReset.hidden = true;
        syncViewControls();
      }
      if (event.target.matches(
            'input[name="field"], [name="sweep"], [name="qc"], [name="map"], '
            + '[name="view"], [name="angles"], [name="angleorder"], [name="equalaxes"]')) {
        reload();
      }
    });
    // Typing in the number inputs should settle before re-rendering. Its
    // own timer, not the slider's: typing a sweep number and nudging the
    // slider must not cancel one another.
    var controlsTimer = null;
    controls.addEventListener("input", function (event) {
      if (event.target.matches('[name="sweep"], [name="qc"]')) {
        clearTimeout(controlsTimer);
        controlsTimer = setTimeout(reload, 600);
      }
    });
  }

  /* --------------------------------------------------------------------
     Sweeps within one file.

     A CfRadial volume can hold dozens of sweeps - CCREST-M and PICASSO
     files run to 16, 25, 51 - and moving between them is a different axis
     from moving between files, which is what the time slider does. The
     control re-renders in place through the same path as the field
     checkboxes.
     -------------------------------------------------------------------- */

  var sweepPicker = document.getElementById("sweep-picker");

  if (sweepPicker) {
    var sweepInput = document.getElementById("sweep");
    var sweepOut = document.getElementById("sweep-readout");
    var sweepAngles = [];
    var sweepAxes = [];
    var sweepModes = [];
    try {
      sweepAngles = JSON.parse(sweepPicker.dataset.angles || "[]");
      sweepAxes = JSON.parse(sweepPicker.dataset.axes || "[]");
      sweepModes = JSON.parse(sweepPicker.dataset.modes || "[]");
    } catch (err) { /* readout just loses the angle */ }

    var sweepIndexOut = sweepOut
      ? sweepOut.querySelector(".sweep-index") : null;
    var sweepDetailOut = sweepOut
      ? sweepOut.querySelector(".sweep-detail") : null;

    // False when the time axis is following an angle this file has not
    // got, so the sweep on screen is a fallback rather than the one asked
    // for. Says so in the readout: a silent substitution is exactly the
    // thing that makes an animation look like the weather moved.
    var sweepMatched = true;

    function sweepDetail(i) {
      var bits = [];
      // "az"/"el" matters: within one manual volume the identifying angle
      // changes meaning from sweep to sweep, so a bare number would mislead.
      if (sweepAngles.length > i) {
        bits.push(((sweepAxes[i] || "") + " " + sweepAngles[i]).trim() + "°");
      }
      if (sweepModes.length > i && sweepModes[i]) bits.push(sweepModes[i]);
      return bits.join(" · ");
    }

    function showSweep() {
      var i = parseInt(sweepInput.value, 10) || 0;
      var total = sweepAngles.length || (parseInt(sweepInput.max, 10) + 1);
      if (sweepIndexOut) sweepIndexOut.textContent = (i + 1) + " / " + total;
      if (sweepDetailOut) {
        sweepDetailOut.textContent = sweepDetail(i);
        var missing = !sweepMatched && lockAngle !== null;
        sweepDetailOut.classList.toggle("sweep-unmatched", missing);
        if (sweepOut) sweepOut.title = missing
          ? "This scan has no sweep at " + lockAngle + "\u00b0; showing the "
            + "nearest one it does have"
          : "";
      }
    }

    /* Follow whatever sweep the user has just chosen. Called from the
       slider, its step buttons and sweep playback - but never from
       arriving at a new frame, where the point is to keep the old angle. */
    function lockToCurrent() {
      var i = parseInt(sweepInput.value, 10) || 0;
      if (sweepAngles.length > i) {
        lockAngle = sweepAngles[i];
        lockAxis = sweepAxes[i] || "";
      } else {
        lockAngle = null;
        lockAxis = "";
      }
      sweepMatched = true;
      scheduleFrameFilter();
    }

    currentSweep = function () {
      return parseInt(sweepInput.value, 10) || 0;
    };

    applySweepLock = function (q, n) {
      q = q.replace(/(^|&)lock=[^&]*/g, "$1")
           .replace(/(^|&)lockaxis=[^&]*/g, "$1")
           .replace(/&&+/g, "&").replace(/&$/, "");
      if (sweepAngles.length > n) {
        q += "&lock=" + encodeURIComponent(sweepAngles[n]);
        if (sweepAxes[n]) q += "&lockaxis=" + encodeURIComponent(sweepAxes[n]);
      }
      return q;
    };

    /* Rebuild the row for a frame the time axis has just moved to. The
       lock is left alone on purpose - it is what chose this sweep. */
    refreshSweepRow = function (sweeps, resolved, matched) {
      if (!sweeps) return;
      sweepAngles = sweeps.angles || [];
      sweepAxes = sweeps.axes || [];
      sweepModes = sweeps.modes || [];
      var total = Math.max(1, sweeps.n_sweeps || 1);
      sweepInput.max = total - 1;
      var i = parseInt(resolved, 10) || 0;
      sweepInput.value = Math.min(Math.max(i, 0), total - 1);
      sweepMatched = matched !== false;
      showSweep();
    };

    // The readout follows the handle immediately; the render waits for the
    // drag to settle, exactly as the time slider does.
    sweepInput.addEventListener("input", function () {
      scrubbing = true;
      lockToCurrent();
      showSweep();
    });
    sweepInput.addEventListener("change", function () {
      scrubbing = false;
      lockToCurrent();
      showSweep();
      reload();
    });

    sweepPicker.querySelectorAll(".sweep-step").forEach(function (btn) {
      btn.addEventListener("click", function () {
        var delta = parseInt(btn.dataset.step, 10);
        var next = (parseInt(sweepInput.value, 10) || 0) + delta;
        var max = parseInt(sweepInput.max, 10) || 0;
        if (next < 0 || next > max) return;
        sweepInput.value = next;
        lockToCurrent();
        showSweep();
        reload();
      });
    });

    /* Playing the sweep axis.

       For a CCREST-M RHI volume this is the animation: 5 to 68 repeats at
       one azimuth, held in a single file that is its own one-frame series,
       so the day slider - and with it the only Play button there used to
       be - is absent. Each step waits for its render rather than running on
       a fixed timer, so a cold volume plays as fast as it can draw instead
       of dropping most of its sweeps on the floor. */
    var sweepPlayBtn = document.getElementById("sweep-play");
    var sweepPlayLabel = document.getElementById("sweep-play-label");
    var sweepPlaying = false;
    var sweepTimer = null;

    setSweepPlaying = function (on) {
      sweepPlaying = on;
      if (sweepPlayLabel) {
        sweepPlayLabel.innerHTML = on
          ? "&#10073;&#10073; Pause" : "&#9654; Play";
      }
      if (sweepPlayBtn) sweepPlayBtn.classList.toggle("btn-primary", on);
      if (!on) {
        clearTimeout(sweepTimer);
        sweepTimer = null;
      }
    };

    function sweepAdvance() {
      if (!sweepPlaying) return;
      var current = parseInt(sweepInput.value, 10) || 0;
      var max = parseInt(sweepInput.max, 10) || 0;
      if (current >= max) {           // the end of the volume
        // As on the time axis, a single sweep has nothing to loop through.
        if (!looping() || max < 1) {
          setSweepPlaying(false);
          return;
        }
        current = -1;                 // wrap: the increment below makes it 0
      }
      sweepInput.value = current + 1;
      lockToCurrent();
      showSweep();
      // applyQuery, not reload: reload is the user-initiated form and would
      // stop the very playback asking for the next sweep.
      applyQuery(function () {
        if (!sweepPlaying) return;
        var delay = parseInt(speedSelect ? speedSelect.value : "500", 10) || 0;
        sweepTimer = setTimeout(sweepAdvance, delay);
      });
    }

    if (sweepPlayBtn) {
      sweepPlayBtn.addEventListener("click", function () {
        if (sweepPlaying) {
          setSweepPlaying(false);
          return;
        }
        // The two axes would fight over the single render lane.
        setPlaying(false);
        if ((parseInt(sweepInput.value, 10) || 0) >=
            (parseInt(sweepInput.max, 10) || 0)) {
          sweepInput.value = 0;
          lockToCurrent();
          showSweep();
          applyQuery(null);
        }
        setSweepPlaying(true);
        sweepAdvance();
      });
    }

    lockToCurrent();
    showSweep();
    query = buildQuery();       // now carrying the opening sweep's angle
  }

  document.addEventListener("camra:themechange", function () {
    reload();                          // figures are drawn server-side
  });

  document.querySelectorAll(".btn-step").forEach(function (btn) {
    btn.addEventListener("click", function () {
      setPlaying(false);
      step(parseInt(btn.dataset.step, 10));
    });
  });

  if (playBtn) {
    playBtn.addEventListener("click", function () {
      if (playing) {
        setPlaying(false);
      } else {
        setSweepPlaying(false);   // one render lane, one thing playing
        if (position >= frames.length - 1) show(0);
        setPlaying(true);
        advance();
      }
    });
  }

  document.addEventListener("keydown", function (event) {
    var tag = (event.target.tagName || "").toLowerCase();
    if (tag === "input" || tag === "select" || tag === "textarea") return;
    // Space on a focused button is already a click. Handling it here as
    // well toggles playback twice, which looks exactly like the key doing
    // nothing - and the button most likely to have the focus is Play.
    if (event.key === " " && tag === "button") return;
    // On a one-frame volume the arrows and space belong to the sweep axis:
    // it is the only axis there is, and the shortcuts would otherwise do
    // nothing at all on a CCREST-M RHI file.
    if (!slider && sweepPicker) {
      var sweepKeys = {ArrowLeft: "-1", ArrowRight: "1"};
      if (sweepKeys[event.key]) {
        event.preventDefault();
        setSweepPlaying(false);
        var target = sweepPicker.querySelector(
          '.sweep-step[data-step="' + sweepKeys[event.key] + '"]');
        if (target) target.click();
        return;
      }
      if (event.key === " ") {
        event.preventDefault();
        var sweepPlay = document.getElementById("sweep-play");
        if (sweepPlay) sweepPlay.click();
        return;
      }
    }
    if (event.key === "ArrowLeft") {
      event.preventDefault(); setPlaying(false); step(-1);
    } else if (event.key === "ArrowRight") {
      event.preventDefault(); setPlaying(false); step(1);
    } else if (event.key === " ") {
      event.preventDefault(); if (playBtn) playBtn.click();
    }
  });

  /* --------------------------------------------------------------------
     Drag to zoom.

     The figure is a server-rendered PNG, so magnifying it in the browser
     would only show bigger pixels. Instead the drag is converted into a
     window in kilometres and the figure is re-rendered over that window,
     at full data resolution.

     Turning a drag into kilometres needs to know where each panel sits in
     the image and what range it covers. /render/<id>.json reports exactly
     that, from the same cached render as the PNG.
     -------------------------------------------------------------------- */

  var zoomBox = document.getElementById("zoom-box");
  var zoomReset = document.getElementById("zoom-reset");
  var rayReset = document.getElementById("ray-reset");
  var geomPromise = null;
  var geomQuery = null;

  /* Resolves with the panel geometry for the query in force when it was
     called, or null if it could not be had.

     This is a promise rather than a plain value because zooming changes the
     axes: a drag made while the new geometry is still loading would
     otherwise be mapped through the previous window and land somewhere
     else entirely. Waiting is correct; guessing is not.

     Panel layout depends on the render parameters, not on which frame of
     the series is showing, so one fetch per query is enough. */
  function ensureGeometry() {
    if (geomQuery === query && geomPromise) return geomPromise;
    geomQuery = query;
    geomPromise = fetch(renderBase + "/" + frames[position].id + ".json?" + query)
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        // Ray playback steps along this; it is refreshed with the
        // geometry so it always describes the figure now on screen.
        rayAt = (d && d.ray) || null;
        return d && d.panels && d.panels.length ? d : null;
      })
      .catch(function () { return null; });   // zoom stays unavailable
    return geomPromise;
  }

  /* Which panel contains this point, in natural image pixels. */
  function panelAt(geom, x, y) {
    if (!geom) return null;
    for (var i = 0; i < geom.panels.length; i++) {
      var p = geom.panels[i];
      if (x >= p.x0 && x <= p.x1 && y >= p.y0 && y <= p.y1) return p;
    }
    return null;
  }

  function clamp(v, lo, hi) { return v < lo ? lo : v > hi ? hi : v; }

  /* Is this point, in natural image pixels, inside that box? */
  function inBox(box, x, y) {
    return x >= box.x0 && x <= box.x1 && y >= box.y0 && y <= box.y1;
  }

  /* Natural image pixels -> seconds along the angle strip's time axis. */
  function toSeconds(strip, x) {
    var fx = (clamp(x, strip.x0, strip.x1) - strip.x0) / (strip.x1 - strip.x0);
    return strip.xmin + fx * (strip.xmax - strip.xmin);
  }

  /* Natural image pixels -> kilometres within one panel. The pixel y axis
     points down and the data y axis points up, hence the flip. */
  function toData(panel, x, y) {
    var fx = (clamp(x, panel.x0, panel.x1) - panel.x0) / (panel.x1 - panel.x0);
    var fy = (clamp(y, panel.y0, panel.y1) - panel.y0) / (panel.y1 - panel.y0);
    return {
      x: panel.xmin + fx * (panel.xmax - panel.xmin),
      y: panel.ymax - fy * (panel.ymax - panel.ymin),
    };
  }

  function setRay(next) {
    ray = next;
    // Clicking chooses a ray outright, so it overrides wherever playback
    // had stepped to.
    rayAngle = null;
    var picker = controls && controls.querySelector('[name="view"]');
    if (picker && next && picker.value !== "ray") {
      picker.value = "ray";
      syncViewControls();
    }
    reload();
  }

  function setRayWindow(next) {
    rayWindow = next;
    if (rayReset) rayReset.hidden = !next;
    reload();
  }

  function setZoom(next) {
    zoom = next;
    if (zoomReset) zoomReset.hidden = !next;
    reload();
  }

  if (img && zoomBox) {
    var dragFrom = null;

    // The image is laid out responsively, so one CSS pixel is not one image
    // pixel; everything is converted through this.
    function imagePoint(event) {
      var rect = img.getBoundingClientRect();
      if (!rect.width || !img.naturalWidth) return null;
      var scale = img.naturalWidth / rect.width;
      return {
        css: { x: event.clientX - rect.left, y: event.clientY - rect.top },
        nat: {
          x: (event.clientX - rect.left) * scale,
          y: (event.clientY - rect.top) * (img.naturalHeight / rect.height),
        },
      };
    }

    function drawBox(a, b) {
      // The box is positioned within .render-frame, the image's offset
      // parent, so add where the image sits inside it.
      zoomBox.hidden = false;
      zoomBox.style.left = (Math.min(a.x, b.x) + img.offsetLeft) + "px";
      zoomBox.style.top = (Math.min(a.y, b.y) + img.offsetTop) + "px";
      zoomBox.style.width = Math.abs(a.x - b.x) + "px";
      zoomBox.style.height = Math.abs(a.y - b.y) + "px";
    }

    img.addEventListener("pointerdown", function (event) {
      if (event.button !== 0) return;
      var point = imagePoint(event);
      if (!point) return;
      ensureGeometry();
      setPlaying(false);
      dragFrom = point;
      event.preventDefault();
      img.setPointerCapture(event.pointerId);
    });

    img.addEventListener("pointermove", function (event) {
      if (!dragFrom) return;
      var point = imagePoint(event);
      if (point) drawBox(dragFrom.css, point.css);
    });

    function endDrag(event) {
      if (!dragFrom) return;
      var from = dragFrom;
      dragFrom = null;
      zoomBox.hidden = true;
      if (img.hasPointerCapture && img.hasPointerCapture(event.pointerId)) {
        img.releasePointerCapture(event.pointerId);
      }

      var point = imagePoint(event);
      if (!point) return;
      var movedX = Math.abs(point.css.x - from.css.x);
      var movedY = Math.abs(point.css.y - from.css.y);

      // Where the gesture began decides what it means, so the geometry has
      // to be in before any of it can be read. It may still be loading
      // after a previous reload, and mapping through stale axes would put
      // the window in the wrong place.
      var at = query;
      setBusy(true);
      ensureGeometry().then(function (geom) {
        setBusy(false);
        if (query !== at) return;   // settings changed under us; drop it

        // A drag along the antenna-angle strip selects an interval of the
        // record rather than a region of space: the panels above are then
        // drawn from just the rays collected in it. Only the horizontal
        // extent is tested, because the strip is a couple of centimetres
        // tall and a deliberate drag across it clears six pixels sideways
        // long before it clears six vertically.
        var strip = geom.angle_panel;
        if (strip && inBox(strip, from.nat.x, from.nat.y)) {
          if (movedX < 6) return;
          var ta = toSeconds(strip, from.nat.x);
          var tb = toSeconds(strip, point.nat.x);
          setRayWindow({ from: +Math.min(ta, tb).toFixed(2),
                         to: +Math.max(ta, tb).toFixed(2) });
          return;
        }

        // A ray panel zooms along range only - its stacked panels have
        // different y units - so a drag there is judged on its horizontal
        // extent alone. Requiring six pixels of height as well would
        // discard the natural gesture, a thin sweep across a panel two
        // centimetres tall, and look like zoom simply not working.
        var rayOnly = currentView() === "ray";

        // A small drag is a click, not a zoom: it picks a ray instead.
        if (movedX < 6 || (!rayOnly && movedY < 6)) {
          if (currentView() !== "scan") return;  // only scan panels are geometry
          var hit = panelAt(geom, point.nat.x, point.nat.y);
          if (!hit) return;                      // outside the panels
          var where = toData(hit, point.nat.x, point.nat.y);
          setRay({ x: +where.x.toFixed(3), y: +where.y.toFixed(3) });
          return;
        }

        // The panel the drag started in decides the window; every panel
        // then shares it, because they are all the same geometry.
        var panel = panelAt(geom, from.nat.x, from.nat.y) ||
                    panelAt(geom, point.nat.x, point.nat.y);
        if (!panel) return;

        var a = toData(panel, from.nat.x, from.nat.y);
        var b = toData(panel, point.nat.x, point.nat.y);
        if (rayOnly) {
          // No y bounds: the server would have to discard them anyway,
          // and leaving them out keeps one window to one cache entry
          // however tall the box happened to be dragged.
          setZoom({ xmin: +Math.min(a.x, b.x).toFixed(3),
                    xmax: +Math.max(a.x, b.x).toFixed(3) });
          return;
        }
        setZoom({
          xmin: +Math.min(a.x, b.x).toFixed(3),
          xmax: +Math.max(a.x, b.x).toFixed(3),
          ymin: +Math.min(a.y, b.y).toFixed(3),
          ymax: +Math.max(a.y, b.y).toFixed(3),
        });
      });
    }

    img.addEventListener("pointerup", endDrag);
    img.addEventListener("pointercancel", function (event) {
      dragFrom = null;
      zoomBox.hidden = true;
      if (img.hasPointerCapture && img.hasPointerCapture(event.pointerId)) {
        img.releasePointerCapture(event.pointerId);
      }
    });
    img.addEventListener("dblclick", function (event) {
      // Whichever of the two a double click lands on: the strip owns the
      // ray selection, the panels own the zoom.
      var point = imagePoint(event);
      if (point && rayWindow) {
        ensureGeometry().then(function (geom) {
          var strip = geom && geom.angle_panel;
          if (strip && inBox(strip, point.nat.x, point.nat.y)) {
            setRayWindow(null);
          } else if (zoom) {
            setZoom(null);
          }
        });
        return;
      }
      if (zoom) setZoom(null);
    });
  }

  if (zoomReset) {
    zoomReset.addEventListener("click", function () { setZoom(null); });
  }

  if (rayReset) {
    rayReset.addEventListener("click", function () { setRayWindow(null); });
  }

  /* --------------------------------------------------------------------
     Pre-rendering: warm the whole series so playback and scrubbing are
     smooth from the first pass.
     -------------------------------------------------------------------- */

  var preBtn = document.getElementById("prerender-btn");
  var preBar = document.getElementById("prerender-bar");
  var preFill = document.getElementById("prerender-fill");
  var preText = document.getElementById("prerender-text");
  var preJob = null;
  var prePoll = null;

  function setPrerenderUI(running) {
    if (preBtn) preBtn.textContent = running ? "Cancel pre-render"
                                             : "Pre-render series";
    // Once shown the bar stays, so the final count and any failures remain
    // readable after the job ends.
    if (preBar && running) preBar.hidden = false;
  }

  function showProgress(d) {
    if (preFill) preFill.style.width = (d.percent || 0) + "%";
    if (preText) {
      // One unit of work is one scan, every sweep inside it included,
      // so "scans" rather than "frames" or "figures".
      var bits = [d.done + " / " + d.total + " scans"];
      if (d.where) bits.push(d.where);
      if (d.status === "running" && d.eta_s) bits.push("~" + d.eta_s + "s left");
      if (d.message) bits.push(d.message);
      preText.textContent = bits.join(" · ");
    }
    if (preBar) preBar.hidden = false;
    if (preFill) {
      preFill.classList.toggle("is-done", d.status === "finished");
      preFill.classList.toggle("is-stopped",
        d.status === "cancelled" || d.status === "error");
    }
  }

  /* Put the controls back to "idle", whatever happened to the job. */
  function endPrerender() {
    clearTimeout(prePoll);
    prePoll = null;
    preJob = null;
    if (preBtn) preBtn.disabled = false;
    setPrerenderUI(false);
  }

  function poll() {
    if (!preJob) return;
    var id = preJob;
    fetch("/prerender/status/" + id)
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        // A poll already in flight when the job was cancelled must not
        // report back, or it would undo the cancel in the UI and schedule
        // itself again.
        if (preJob !== id) return;
        if (!d) {
          // The server does not know this job: it was pruned, or the
          // process that held it died and it cannot be adopted. Say so.
          // Returning quietly here used to leave the button reading
          // "Cancel pre-render" for ever, with nothing behind it.
          endPrerender();
          if (preText) {
            preText.textContent =
              "Lost track of this pre-render. Reload the page to pick it "
              + "up again, or start another.";
          }
          return;
        }
        showProgress(d);
        if (d.status === "running") {
          prePoll = setTimeout(poll, 1000);
        } else {
          // Everything is on the server's disk now, but the browser has
          // still never seen most of those URLs - so start pulling them
          // in rather than marking them ready, which would skip the
          // spinner and then stall on a fetch that had not happened.
          if (d.status === "finished") {
            // The whole answer to "what is cached?" just changed.
            sweepsReadyFor = null;
            prefetchNext();
          }
          endPrerender();
        }
      })
      .catch(function () { if (preJob === id) endPrerender(); });
  }

  if (preBtn) {
    preBtn.addEventListener("click", function () {
      if (preJob) {
        // Stop polling straight away so nothing in flight can overwrite
        // what the cancel reports back.
        var cancelling = preJob;
        clearTimeout(prePoll);
        prePoll = null;
        preJob = null;
        preBtn.disabled = true;
        if (preText) preText.textContent = "Cancelling…";
        fetch("/prerender/cancel/" + cancelling, { method: "POST" })
          .then(function (r) { return r.ok ? r.json() : null; })
          .then(function (d) {
            endPrerender();
            // The reply carries the final state, so show that rather than
            // leaving the bar on whatever the last poll happened to say.
            if (!d) {
              if (preText) preText.textContent = "Pre-render cancelled.";
              return;
            }
            showProgress(d);
            if (d.status === "running" && preText) {
              // The in-process backend stops at a frame boundary, so it is
              // still briefly busy when it answers.
              preText.textContent = d.done + " / " + d.total +
                " frames · stopping after the current frame.";
              // Look once more when it has had time to stop, so the bar
              // ends on the final count instead of on "stopping".
              setTimeout(function () {
                fetch("/prerender/status/" + cancelling)
                  .then(function (r) { return r.ok ? r.json() : null; })
                  .then(function (f) {
                    // Not if another job has been started in the meantime.
                    if (f && f.status !== "running" && !preJob) showProgress(f);
                  })
                  .catch(function () { /* leave the note as it is */ });
              }, 2500);
            }
          })
          .catch(function () {
            endPrerender();
            if (preText) preText.textContent = "Pre-render cancelled.";
          });
        return;
      }
      var id = frames[position].id;
      preBtn.disabled = true;
      fetch("/prerender/" + id + "?" + query, { method: "POST" })
        .then(function (r) { return r.json(); })
        .then(function (d) {
          preBtn.disabled = false;
          if (d.error) { if (preText) preText.textContent = d.error; return; }
          showProgress(d);
          if (d.status === "running") {
            preJob = d.id;
            setPrerenderUI(true);
            prePoll = setTimeout(poll, 800);
          }
        })
        .catch(function () {
          preBtn.disabled = false;
          if (preText) preText.textContent = "Could not start pre-render.";
        });
    });

    /* Pick up a job that is already running for these settings.

       A pre-render outlives the page that started it, and a batch one
       outlives the web process too. Without this, a reload - or a server
       restart, which happens often enough on a shared machine - leaves the
       cluster rendering away with nothing watching it, which is
       indistinguishable from a pre-render that never ran. Asked once, at
       load: after the field set changes, a job for the old settings is not
       the one this page wants to watch. */
    fetch("/prerender/" + pane.dataset.scanId + "?" + query)
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (d) {
        if (!d || !d.id || preJob) return;
        preJob = d.id;
        setPrerenderUI(d.status === "running");
        showProgress(d);
        if (d.status === "running") prePoll = setTimeout(poll, 1000);
        else endPrerender();
      })
      .catch(function () { /* nothing to resume */ });
  }

  /* The server rendered the initial <img> without a theme parameter, i.e. in
     the light theme. If the page is actually in dark mode, that first frame
     is wrong and has to be re-requested. */
  if (currentTheme() === "dark") {
    show(position);
  } else {
    cache[position] = true;
    prefetchNext();
  }

  // Fetch the panel geometry up front so the first drag can zoom straight
  // away rather than being swallowed while it loads.
  ensureGeometry();

  /* ---------------------------------------------------------------- MP4

     Exports the frames the time slider would play - `frames`, so any angle
     filter is already applied - at whatever settings are on screen right
     now, which is why buildQuery() is called at click time rather than the
     `query` captured at load.

     A cold frame takes a second or two, so this is a background job polled
     for progress, the same shape as the pre-render above. Running a
     pre-render first makes an export nearly instant. */
  var exportBtn = document.getElementById("export-btn");
  if (exportBtn) {
    var exportBar = document.getElementById("export-bar");
    var exportFill = document.getElementById("export-fill");
    var exportText = document.getElementById("export-text");
    var exportFps = document.getElementById("export-fps");
    var exportJob = null;
    var exportPoll = null;

    function exportShow(d) {
      if (exportBar) exportBar.hidden = false;
      if (exportFill) exportFill.style.width = (d.percent || 0) + "%";
      if (!exportText) return;
      if (d.status === "running") {
        var eta = d.eta_s ? ", about " + Math.round(d.eta_s) + " s left" : "";
        exportText.textContent =
          "Encoding " + d.done + " of " + d.total + " frames" + eta + ".";
      } else if (d.status === "finished") {
        exportText.innerHTML = "";
        var link = document.createElement("a");
        link.href = "/export/download/" + d.id;
        link.textContent = "Download " + d.name +
          (d.size_mb ? " (" + d.size_mb + " MB)" : "");
        exportText.appendChild(link);
        if (d.message) {
          exportText.appendChild(document.createTextNode(" — " + d.message));
        }
      } else {
        exportText.textContent = d.message || d.status;
      }
    }

    function exportTick() {
      if (!exportJob) return;
      fetch("/export/status/" + exportJob)
        .then(function (r) { return r.ok ? r.json() : null; })
        .then(function (d) {
          if (!d) return;
          exportShow(d);
          if (d.status === "running") {
            exportPoll = setTimeout(exportTick, 1000);
          } else {
            exportJob = null;
            exportBtn.disabled = false;
            exportBtn.textContent = "Export MP4";
          }
        })
        .catch(function () { exportJob = null; exportBtn.disabled = false; });
    }

    exportBtn.addEventListener("click", function () {
      if (exportJob) {
        fetch("/export/cancel/" + exportJob, { method: "POST" });
        if (exportPoll) clearTimeout(exportPoll);
        exportJob = null;
        exportBtn.disabled = false;
        exportBtn.textContent = "Export MP4";
        if (exportText) exportText.textContent = "Export cancelled.";
        return;
      }
      var ids = frames.map(function (f) { return f.id; }).join(",");
      var fps = exportFps && exportFps.value ? exportFps.value : "4";
      var url = "/export/" + frames[position].id + ".mp4?" +
        buildQuery() + "&frames=" + ids + "&fps=" + fps;
      exportBtn.disabled = true;
      fetch(url, { method: "POST" })
        .then(function (r) { return r.json(); })
        .then(function (d) {
          exportBtn.disabled = false;
          exportShow(d);
          if (d.status === "running") {
            exportJob = d.id;
            exportBtn.textContent = "Cancel export";
            exportPoll = setTimeout(exportTick, 800);
          }
        })
        .catch(function () {
          exportBtn.disabled = false;
          if (exportText) exportText.textContent = "Could not start export.";
        });
    });
  }
})();
