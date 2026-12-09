#!/usr/bin/env python
"""Check CAMRa antenna pointing using ground clutter as a fixed target.

Ground clutter does not move, so it must appear at the same angle in every
scan that crosses it.  If the recorded angles carry a timing error -- the
angle stamped on a ray belonging to a slightly different instant than the
one the samples were taken at -- the clutter appears displaced *along the
direction of travel*, by

    displacement = timing error x scan rate

The displacement reverses when the scan direction reverses, so differencing
a pair of scans taken in opposite directions over the same clutter isolates
it.  A static pointing error (encoder offset, axis tilt, misalignment)
affects both scans identically and cancels in the difference, which is what
makes this test specific to timing.

    difference = (decreasing-angle scan) - (increasing-angle scan)
               = 2 x timing error x scan rate

For RHI that is (down scan) - (up scan) and the axis is elevation; for PPI
it is (anticlockwise) - (clockwise) and the axis is azimuth.

The clutter position within a scan is measured by least-squares fit of a
Gaussian to the native angle samples of one range gate.  No interpolation
onto a finer grid is used anywhere.  That matters: the rays sample the
clutter only about three times across the 0.28 deg beam, and interpolating
such a profile makes the estimate sensitive to where the ray grid happens
to fall relative to the peak.  Because the up and down scans of a pair
generally have different grid phase, an interpolating estimator produces a
spurious, apparently angle-dependent, signal.  Use --null to confirm the
estimator returns zero for a synthetic target that really is at the same
place in both scans.

What the number means
---------------------
This measures the *residual* error in the L1 product as it stands, after
whatever correction the processing already applied.  ``camra_utils.py``
applies ``angle -= (0.5*ray_duration + duration_offset) * scan_rate``, so a
measured residual of +d seconds is always removed by changing the offset by
-d.  That is an *additional* change, not an absolute value: it happens to
be the absolute value as well only for campaigns processed with an offset
of zero.  Offsets in force at the time of writing: PICASSO, CCREST-M and
KASBEX 0.0; WOEST -0.05 for RHI and -0.12 for PPI.  Confirm by differencing
an L1 file against its raw counterpart rather than trusting the source,
which carries only the most recent campaign's values.

Reference results
-----------------
Measured 2026-12, for comparison when this is re-run.  "latency" is the
total implied lag between the angle stamp and the end of the dwell, that
is ``residual - offset_applied``::

    campaign   scan  rate deg/s   residual deg       residual  applied  latency
    picasso    rhi   0.25         +0.0343 +/- 0.0022   +69 ms     0.0     69 ms
    picasso    ppi   1.00         +0.1143 +/- 0.0089   +57 ms     0.0     57 ms
    picasso    ppi   0.50         +0.0527 +/- 0.0095   +52 ms     0.0     52 ms
    picasso    ppi   0.10         +0.0013 +/- 0.0111    (floor)   0.0      --
    picasso    rhi   0.25 control -0.0006 +/- 0.0024     zero      --      --
    woest      rhi   0.50         +0.0115 +/- 0.0027   +12 ms    -0.05    62 ms
    ccrest-m   rhi   0.51         +0.0031 +/- 0.0014    +3 ms      0.0      3 ms
    dymecs     rhi   0.40         +0.0177 +/- 0.0034   +22 ms    -0.05    72 ms
    dymecs     ppi   2.02         -0.2094 +/- 0.0113   -52 ms    -0.118   66 ms
    dymecs     ppi   2.02 control +0.0121 +/- 0.0089     zero      --      --

    woest v1.0.2, the same 20 pairs on 2023-06-02, after the fix:
    woest      rhi   0.50         -0.0009 +/- 0.0029    -1 ms    -0.062     0 ms

The latency column is the point.  WOEST has a 0.219 s dwell and PICASSO a
0.422 s one, yet both imply the same ~60 ms lag, so the error is a fixed
latency in seconds and not a fixed fraction of the dwell -- the two models
predict opposite signs for WOEST and the measurement picks the former.
CCREST-M is the exception and is already right; its 0.5*T happens to match.

DYMECS (2012) supports the same model, at 72 ms on elevation and 66 ms on
azimuth, and is the clearest warning about the "applied" column.  Its two
*residuals* have opposite signs, +22 ms and -52 ms, which reads as the two
axes disagreeing until you check what was already applied: its L1 was built
with the WOEST constants, -0.050 for RHI and -0.118 for PPI, not the zero
its absence from ANGLE_TIMING suggests.  Subtract those and both axes land
on ~70 ms like everything else.  Measure the applied offset from the data
-- difference an L1 file against its raw counterpart, per axis -- rather
than reading it off the source, or a reprocessed campaign will quietly get
somebody else's constant.

The DYMECS azimuth residual is sound on its own terms: flat across four
azimuth quadrants and across 5-40 km, a same-direction control of +0.012
+/- 0.009, a synthetic null that recovers an injected offset exactly, and
PICASSO re-run through the same code path reproducing its old number to
four decimals.  Its weak point is sampling -- a 2 deg/s PPI advances 0.234
deg per ray against a 0.28 deg beam, barely one sample per beamwidth, where
a 0.4 deg/s RHI gets six.

DYMECS cannot be fixed by the dish_time route below: there the offset is
bimodal, 0.98 s on 43% of files and 5.39 s on 34%, rather than the steady
39 ms of the modern campaigns.

The raw files record this directly and the processing ignores it: alongside
``time`` they carry ``dish_time``, the instant the antenna position was
read, consistently 39 ms earlier in every campaign and scan type checked.
Using ``dish_time`` instead of assuming the angle belongs to the end of the
ray would account for most of the 60 ms without any tuned constant.  Note
also that the raw ``elevation``/``azimuth`` long_name claims the angle is
"at the start of the beamwidth"; the clutter measurement contradicts that
outright, since a start-of-dwell angle would give a ~0.21 deg up/down
difference for PICASSO rather than the observed 0.034 deg.

Examples
--------
Elevation, consecutive up/down RHI files at one azimuth and scan rate::

    python pointing_check.py rhi --campaign picasso --azimuth 270 --rate 0.25

Elevation, alternating sweeps inside one multi-sweep volume::

    python pointing_check.py rhi --file .../20240320-142355_rhi-ccrest1_l1_v1.0.0.nc

Azimuth, clockwise/anticlockwise PPI pairs, with the breakdown by target
azimuth and range that shows the error is a timing error and not geometry::

    python pointing_check.py ppi --campaign picasso --rate 1.0 --by-angle --by-range

Control: pair scans travelling the *same* way, which must return zero::

    python pointing_check.py rhi --campaign picasso --azimuth 270 --rate 0.25 \
        --same-direction

Validation: known synthetic shifts sampled on the real ray grids::

    python pointing_check.py ppi --campaign picasso --rate 1.0 --null

Data laid out some other way, such as the published CEDA version::

    python pointing_check.py rhi --rate 0.5 --path \
        /badc/ncas-cao/data/ncas-radar-camra-1/20230602_woest/v1.0.1/level1
"""

import argparse
import glob
import os
import re
import sys

import netCDF4
import numpy as np
from scipy.optimize import least_squares

DEFAULT_ROOT = ("/gws/pw/j07/ncas_obs_vol2/cao/processing/"
                "ncas-radar-camra-1")

#: CAMRa one-way half-power beamwidth, degrees.  Used as the starting guess
#: for the fitted peak width.
BEAMWIDTH = 0.28

#: ``..._cao_YYYYMMDD-HHMMSS_<scan>_l1_...`` in the file name.
_STAMP = re.compile(r"_cao_(\d{8})-(\d{6})_")

#: Per-axis defaults.  These differ because the two scan types see clutter
#: very differently: an RHI crosses the skyline once at low elevation, so
#: gates are selected by having any strong return and the whole elevation
#: range below ``angle_max`` is used; a PPI sweeps past many separate
#: targets, so each gate's peak has to be checked for isolation before its
#: position means anything.
AXIS_DEFAULTS = {
    "rhi": dict(
        angle_var="elevation",
        range_km=(10.0, 26.0),
        angle_max=1.8,
        min_dbz=10.0,
        isolation=None,
        width_limits=None,
        clamp="scan",
        min_rays=20,
        max_separation=0.6,
        min_targets=10,
        max_gap_s=900.0,
        rate_tol=0.03,
        max_fixed_diff=0.1,
        min_overlap=0.7,
    ),
    "ppi": dict(
        angle_var="azimuth",
        range_km=(2.0, 40.0),
        angle_max=None,
        min_dbz=20.0,
        isolation=1.0,
        width_limits=(0.1, 0.9),
        clamp="window",
        min_rays=40,
        max_separation=0.6,
        min_targets=10,
        max_gap_s=1200.0,
        rate_tol=0.05,
        max_fixed_diff=0.1,
        min_overlap=0.7,
    ),
}


# --------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------

def _unwrap_deg(values):
    """Unwrap an angle series so a scan through north stays monotonic."""
    return np.unwrap(np.deg2rad(values)) * 180.0 / np.pi


def _summarise(path, angle_var, min_rays):
    """Cheap pass over one file: scan rate, fixed angle, start time."""
    try:
        ds = netCDF4.Dataset(path)
    except OSError:
        return None
    try:
        angles = np.asarray(ds.variables[angle_var][:], float)
        times = np.asarray(ds.variables["time"][:], float)
        other = "azimuth" if angle_var == "elevation" else "elevation"
        fixed = float(np.median(ds.variables[other][:]))
    except (KeyError, IndexError):
        return None
    finally:
        ds.close()
    if angles.size < min_rays or times.size != angles.size:
        return None
    if angle_var == "azimuth":
        angles = _unwrap_deg(angles)
    dt = np.median(np.diff(times))
    if not np.isfinite(dt) or dt <= 0:
        return None
    rate = float(np.median(np.diff(angles)) / dt)
    if not np.isfinite(rate) or rate == 0.0:
        return None
    stamp = _STAMP.search(os.path.basename(path))
    return dict(path=path, rate=rate, fixed=fixed, start=float(times[0]),
                lo=float(angles.min()), hi=float(angles.max()),
                span=float(angles.max() - angles.min()),
                stamp="".join(stamp.groups()) if stamp else "")


def read_scan(path, cfg, rays=None):
    """Clutter power against scan angle for one scan.

    ``rays`` optionally restricts to a ``(start, stop)`` ray slice, which is
    how one sweep of a multi-sweep volume is selected.

    Returns a dict with the angles sorted ascending, the matching power
    columns, the gate index each column came from, and the scan rate -- or
    None if the scan is unusable.
    """
    angle_var = cfg["angle_var"]
    ds = netCDF4.Dataset(path)
    try:
        angles = np.asarray(ds.variables[angle_var][:], float)
        times = np.asarray(ds.variables["time"][:], float)
        rng = np.asarray(ds.variables["range"][:], float) / 1000.0
        if rays is not None:
            start, stop = rays
            angles, times = angles[start:stop], times[start:stop]
        if angles.size < cfg["min_rays"]:
            return None
        if angle_var == "azimuth":
            angles = _unwrap_deg(angles)
        keep = np.nonzero((rng >= cfg["range_km"][0])
                          & (rng <= cfg["range_km"][1]))[0]
        if keep.size < 2:
            return None
        g0, g1 = int(keep[0]), int(keep[-1]) + 1
        dt = np.median(np.diff(times))
        if not np.isfinite(dt) or dt <= 0:
            return None
        rate = float(np.median(np.diff(angles)) / dt)
        if rays is not None:
            z = ds.variables["DBZ_H"][rays[0]:rays[1], g0:g1]
        else:
            z = ds.variables["DBZ_H"][:, g0:g1]
        z = np.ma.filled(np.asarray(z, float), np.nan)
    except (KeyError, IndexError):
        return None
    finally:
        ds.close()

    order = np.argsort(angles)
    angles, z = angles[order], z[order]
    if cfg["angle_max"] is not None:
        below = angles <= cfg["angle_max"]
        angles, z = angles[below], z[below]
    if angles.size < 6:
        return None

    power = np.where(np.isfinite(z), 10.0 ** (z / 10.0), 0.0)
    strong = power.max(axis=0) > 10.0 ** (cfg["min_dbz"] / 10.0)
    if strong.sum() < cfg["min_targets"]:
        return None
    gates = np.arange(g0, g1)[strong]
    return dict(angles=angles, power=power[:, strong], gates=gates,
                range_km=rng[gates], rate=rate, dwell=float(dt),
                step=float(np.median(np.diff(angles))), path=path)


# --------------------------------------------------------------------------
# peak position
# --------------------------------------------------------------------------

def fit_centre(angles, power, cfg):
    """Gaussian centre of the clutter peak in one gate, or None.

    Fitted to the seven native samples around the maximum, solving for
    amplitude, centre, width and background together so that a sloping
    background does not pull the centre.
    """
    i = int(np.argmax(power))
    if i < 1 or i > angles.size - 2:
        return None
    if power[i] <= 0.0:
        return None

    isolation = cfg["isolation"]
    if isolation is not None:
        # Reject gates holding more than one target: a neighbouring peak of
        # comparable strength makes "the" clutter position meaningless.
        span = angles[-1] - angles[0]
        far = np.abs(angles - angles[i]) > min(isolation, 0.35 * span)
        if far.any() and power[far].max() > 0.5 * power[i]:
            return None

    lo, hi = max(0, i - 3), min(angles.size, i + 4)
    a, p = angles[lo:hi], power[lo:hi]
    if a.size < 4:
        return None
    base = p.min()
    amp0 = max(p.max() - base, 1e-9)

    def residual(q):
        amp, centre, width, bg = q
        model = amp * np.exp(-4 * np.log(2)
                             * ((a - centre) / max(width, 0.05)) ** 2) + bg
        return model - p

    if cfg["clamp"] == "window":
        c_lo, c_hi, w_hi = a[0], a[-1], 2.0
    else:
        c_lo, c_hi, w_hi = angles[0] - 0.3, angles[-1] + 0.3, 1.0
    try:
        sol = least_squares(
            residual, [amp0, angles[i], BEAMWIDTH, base],
            bounds=([0.0, c_lo, 0.1, -abs(base) - 1e-9],
                    [np.inf, c_hi, w_hi, abs(base) + amp0]),
            max_nfev=200)
    except (ValueError, RuntimeError):
        return None
    _, centre, width, _ = sol.x
    limits = cfg["width_limits"]
    if limits is not None and not (limits[0] <= width <= limits[1]):
        return None
    return float(centre)


def scan_centres(scan, cfg):
    """Fitted clutter position per gate, keyed by gate index."""
    out = {}
    for col, gate in enumerate(scan["gates"]):
        centre = fit_centre(scan["angles"], scan["power"][:, col], cfg)
        if centre is not None:
            out[int(gate)] = centre
    return out


def pair_differences(forward, backward, cfg):
    """Per-gate (decreasing - increasing) clutter displacement.

    ``forward`` is the scan with increasing angle, ``backward`` the one with
    decreasing angle.  Gates are matched by gate index, so both members of a
    difference are the same physical range.
    """
    a = scan_centres(forward, cfg)
    b = scan_centres(backward, cfg)
    km = dict(zip(forward["gates"].tolist(), forward["range_km"].tolist()))
    rows = []
    for gate in sorted(set(a) & set(b)):
        diff = b[gate] - a[gate]
        if abs(diff) >= cfg["max_separation"]:
            continue
        rows.append((0.5 * (a[gate] + b[gate]), km[gate], diff))
    return rows


# --------------------------------------------------------------------------
# pair selection
# --------------------------------------------------------------------------

def list_files(base, axis, start, end):
    """L1 files of one scan type under ``base``, sorted by timestamp.

    The search is recursive because nothing agrees on depth: PICASSO and
    CCREST-M put files straight in ``L1/<date>/``, WOEST adds a period
    directory ``L1/<date>/{iop,sop,other}/``, and the CEDA archive uses
    ``level1/<period>/YYYY/MM/DD/`` instead.  The date therefore comes from
    the file name rather than from the directory.

    Because the search is recursive it also finds the scratch copies that
    sit beside the data -- ``prev``, ``keep``, ``csv`` and the like.  Those
    are the same scans again, so a duplicate basename is dropped in favour
    of the shallowest path.  Left in, they pair a scan against a copy of
    itself: the angles are identical, so the difference is exactly zero and
    a control that should expose a problem silently passes instead.
    """
    pattern = os.path.join(base, "**", f"*_{axis}*_l1_*.nc")
    found = {}
    for path in glob.glob(pattern, recursive=True):
        name = os.path.basename(path)
        stamp = _STAMP.search(name)
        if stamp is None:
            continue
        date = stamp.group(1)
        if start and date < start:
            continue
        if end and date > end:
            continue
        depth = path.count(os.sep)
        previous = found.get(name)
        if previous is None or depth < previous[0]:
            found[name] = (depth, date + stamp.group(2), path)
    return [path for _, _, path in
            sorted(found.values(), key=lambda item: (item[1], item[2]))]


def select_scans(paths, cfg, rate, fixed, min_span=1.5):
    """Files matching the wanted scan rate and fixed angle.

    ``fixed`` is the angle the scan type holds constant: azimuth for an
    RHI, elevation for a PPI.
    """
    chosen = []
    for path in paths:
        info = _summarise(path, cfg["angle_var"], cfg["min_rays"])
        if info is None or info["span"] < min_span:
            continue
        if rate is not None and abs(abs(info["rate"]) - rate) > cfg["rate_tol"]:
            continue
        if fixed is not None and abs(info["fixed"] - fixed) > 0.6:
            continue
        chosen.append(info)
    return chosen


def find_pairs(scans, cfg, same_direction=False, across_volumes=False):
    """Files on the same day scanning opposite ways.

    Returned as ``(increasing, decreasing)``; with ``same_direction`` the
    pair is ``(first, second)`` and is expected to difference to zero.

    Pairs do not overlap: a scan used as the second member of one pair is
    not reused as the first member of the next, so the per-pair values are
    independent and their scatter is a fair error estimate.

    The two scans must also hold the *same* fixed angle and cover the same
    sector.  This matters more than it looks: a volume scan steps elevation
    between consecutive PPIs, and clutter seen at 1.0 deg elevation is a
    different piece of terrain from clutter seen at 1.5 deg, so pairing
    across the step produces a large coherent difference that has nothing
    to do with pointing.

    By default only consecutive files are considered, which suits a scan
    pattern that repeats the same geometry back to back.  ``across_volumes``
    instead groups the day's scans by fixed angle and pairs within each
    group, which is what a stepped volume needs: DYMECS steps elevation on
    every sweep and alternates direction, so no two consecutive PPIs ever
    share an elevation and the matching scan is one volume later.  Ground
    clutter is static, so the wider separation costs nothing as long as
    ``max_gap_s`` keeps it to minutes.
    """
    if across_volumes:
        pairs = []
        by_day = {}
        for scan in scans:
            by_day.setdefault(scan["stamp"][:8], []).append(scan)
        for day in sorted(by_day):
            for group in _angle_groups(by_day[day], cfg["max_fixed_diff"]):
                group.sort(key=lambda s: s["start"])
                pairs.extend(_walk_pairs(group, cfg, same_direction))
        pairs.sort(key=lambda p: min(p[0]["start"], p[1]["start"]))
        return pairs
    return _walk_pairs(scans, cfg, same_direction)


def _angle_groups(scans, tol):
    """Scans clustered by fixed angle, each cluster within ``tol``.

    Greedy on the sorted angles rather than binning, so two scans a shade
    either side of a bin edge still land together.
    """
    groups = []
    for scan in sorted(scans, key=lambda s: s["fixed"]):
        if groups and abs(scan["fixed"] - groups[-1][0]["fixed"]) <= tol:
            groups[-1].append(scan)
        else:
            groups.append([scan])
    return groups


def _walk_pairs(scans, cfg, same_direction=False):
    """Pair neighbouring entries of an already ordered list."""
    pairs = []
    i = 0
    while i < len(scans) - 1:
        first, second = scans[i], scans[i + 1]
        i += 1
        if first["stamp"][:8] != second["stamp"][:8]:
            continue
        if abs(second["start"] - first["start"]) > cfg["max_gap_s"]:
            continue
        if abs(first["fixed"] - second["fixed"]) > cfg["max_fixed_diff"]:
            continue
        overlap = (min(first["hi"], second["hi"])
                   - max(first["lo"], second["lo"]))
        if overlap < cfg["min_overlap"] * min(first["span"], second["span"]):
            continue
        opposed = first["rate"] * second["rate"] < 0
        if same_direction == opposed:
            continue
        if same_direction:
            pairs.append((first, second))
        else:
            pairs.append((first, second) if first["rate"] > 0
                         else (second, first))
        i += 1
    return pairs


def sweep_pairs(path, cfg, limit):
    """Alternating sweeps inside one multi-sweep volume."""
    ds = netCDF4.Dataset(path)
    try:
        starts = np.asarray(ds.variables["sweep_start_ray_index"][:], int)
        ends = np.asarray(ds.variables["sweep_end_ray_index"][:], int)
    except KeyError:
        ds.close()
        return []
    ds.close()
    scans = []
    for s in range(min(starts.size, 2 * limit)):
        scan = read_scan(path, cfg, rays=(int(starts[s]), int(ends[s]) + 1))
        if scan is not None:
            scans.append(scan)
    pairs = []
    i = 0
    while i < len(scans) - 1:
        first, second = scans[i], scans[i + 1]
        i += 1
        if first["rate"] * second["rate"] >= 0:
            continue
        pairs.append((first, second) if first["rate"] > 0
                     else (second, first))
        i += 1
    return pairs


# --------------------------------------------------------------------------
# null test
# --------------------------------------------------------------------------

def synthetic_null(forward, backward, cfg, truth, n_targets=120, seed=0):
    """Run the estimator on point targets placed at known angles.

    The real ray grids -- and so the real sampling phase of each scan -- are
    kept; only the data are synthetic.  Anything the estimator returns other
    than ``truth`` is its own bias.
    """
    rng = np.random.default_rng(seed)
    # Keep the targets clear of the scan edges by the half-width of the
    # seven-sample fit window, so every synthetic peak is fitted the same
    # way a real one in the middle of the scan would be.  The margin has to
    # scale with the ray step: a CCREST RHI only has ~16 rays below 1.8 deg
    # elevation, and a fixed margin would consume the whole scan.
    margin = 3.5 * max(abs(forward["step"]), abs(backward["step"]))
    lo = max(forward["angles"][0], backward["angles"][0]) + margin
    hi = min(forward["angles"][-1], backward["angles"][-1]) - margin
    if not (hi > lo):
        return None
    targets = rng.uniform(lo, hi, n_targets)
    amps = 10.0 ** rng.uniform(3.0, 5.0, n_targets)

    def build(scan, shift):
        power = np.empty((scan["angles"].size, n_targets))
        for k, (centre, amp) in enumerate(zip(targets, amps)):
            d = scan["angles"] - (centre + shift)
            power[:, k] = (amp * np.exp(-4 * np.log(2) * (d / BEAMWIDTH) ** 2)
                           + 0.02 * amp)
        return dict(angles=scan["angles"], power=power,
                    gates=np.arange(n_targets),
                    range_km=np.zeros(n_targets))

    rows = pair_differences(build(forward, 0.0), build(backward, truth), cfg)
    if len(rows) < cfg["min_targets"]:
        return None
    return float(np.median([r[2] for r in rows]))


# --------------------------------------------------------------------------
# reporting
# --------------------------------------------------------------------------

def _stats(values):
    v = np.asarray(values, float)
    if v.size == 0:
        return float("nan"), float("nan")
    if v.size == 1:
        return float(v[0]), float("nan")
    return float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size))


def _bin_table(rows, column, edges, label, unit=""):
    print(f"\n   {label:>22} {'n':>5} {'difference':>11} {'scatter':>8}")
    values = np.asarray([r[column] for r in rows], float)
    diffs = np.asarray([r[2] for r in rows], float)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (values >= lo) & (values < hi)
        if m.sum() < 8:
            continue
        tag = f"{lo:g}-{hi:g}{unit}"
        print(f"   {tag:>22} {m.sum():5d} {np.median(diffs[m]):+11.4f} "
              f"{diffs[m].std():8.4f}")


def report(label, axis, rate, per_pair, rows, args):
    print()
    if not per_pair:
        print(f"{label}: no usable pairs")
        return
    mean, se = _stats(per_pair)
    direction = "down - up" if axis == "rhi" else "anticlockwise - clockwise"
    print(f"{label}")
    print(f"   pairs {len(per_pair)}, clutter targets {len(rows)}, "
          f"scan rate {rate:.3f} deg/s")
    print(f"   {direction}:  {mean:+.4f} +/- {se:.4f} deg"
          f"   (median of pairs {np.median(per_pair):+.4f})")
    if args.same_direction:
        print("   control pairing -- this should be consistent with zero")
        return
    print(f"   pointing error per scan:  {mean / 2:+.4f} deg")
    if rate:
        timing = mean / 2 / rate
        print(f"   implied timing error:     {timing * 1000:+.0f} ms"
              f"   ({'over' if timing > 0 else 'under'}-corrected)")
        key = "duration_offset" if axis == "rhi" else "duration_offset_ppi"
        print(f"   suggested camra_utils.py {key} = {-timing:+.3f}")
    if args.by_angle and rows:
        values = np.asarray([r[0] for r in rows], float)
        edges = np.linspace(values.min(), values.max(), 7)
        _bin_table(rows, 0, edges,
                   "elevation" if axis == "rhi" else "azimuth", " deg")
    if args.by_range and rows:
        _bin_table(rows, 1, [2, 5, 10, 20, 40, 80], "range", " km")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def build_config(axis, args):
    cfg = dict(AXIS_DEFAULTS[axis])
    if args.range is not None:
        cfg["range_km"] = tuple(args.range)
    if args.angle_max is not None:
        cfg["angle_max"] = args.angle_max
    if args.min_dbz is not None:
        cfg["min_dbz"] = args.min_dbz
    if args.isolation is not None:
        cfg["isolation"] = None if args.isolation <= 0 else args.isolation
    if args.rate_tol is not None:
        cfg["rate_tol"] = args.rate_tol
    return cfg


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("axis", choices=("rhi", "ppi"),
                   help="rhi tests the elevation axis, ppi the azimuth axis")
    p.add_argument("--campaign", default="picasso",
                   help="campaign directory under the data root "
                        "(default: %(default)s)")
    p.add_argument("--root", default=DEFAULT_ROOT,
                   help="data root holding <campaign>/L1/<date>/")
    p.add_argument("--path",
                   help="search this directory tree directly instead of "
                        "<root>/<campaign>/L1, for data laid out some other "
                        "way such as the CEDA archive")
    p.add_argument("--file", help="single multi-sweep volume; pair its "
                                  "alternating sweeps instead of whole files")
    p.add_argument("--start", help="first date to use, YYYYMMDD")
    p.add_argument("--end", help="last date to use, YYYYMMDD")
    p.add_argument("--azimuth", type=float,
                   help="RHI only: use scans at this fixed azimuth, deg")
    p.add_argument("--elevation", type=float,
                   help="PPI only: use scans at this fixed elevation, deg")
    p.add_argument("--rate", type=float,
                   help="use scans at this |scan rate| in deg/s; required "
                        "unless --file is given, since the whole point is "
                        "that the error scales with it")
    p.add_argument("--rate-tol", type=float,
                   help="tolerance on the scan rate match, deg/s")
    p.add_argument("--max-pairs", type=int, default=8,
                   help="stop after this many pairs (default: %(default)s)")
    p.add_argument("--range", type=float, nargs=2, metavar=("LO", "HI"),
                   help="range window to take clutter from, km")
    p.add_argument("--angle-max", type=float,
                   help="RHI only: highest elevation to use, deg")
    p.add_argument("--min-dbz", type=float,
                   help="reflectivity a gate must reach to count as clutter")
    p.add_argument("--isolation", type=float,
                   help="reject a gate if another peak above half the maximum "
                        "lies more than this many degrees away; 0 disables")
    p.add_argument("--across-volumes", action="store_true",
                   help="pair scans at the same fixed angle from different "
                        "volumes, not just consecutive files; needed where a "
                        "volume steps elevation on every sweep (DYMECS PPIs)")
    p.add_argument("--same-direction", action="store_true",
                   help="control run: pair scans travelling the same way, "
                        "which must difference to zero")
    p.add_argument("--by-angle", action="store_true",
                   help="also break the result down by target angle")
    p.add_argument("--by-range", action="store_true",
                   help="also break the result down by target range")
    p.add_argument("--null", action="store_true",
                   help="validate the estimator on synthetic targets at known "
                        "positions, sampled on the real ray grids")
    p.add_argument("--quiet", action="store_true",
                   help="suppress the per-pair lines")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.axis == "rhi" and args.elevation is not None:
        sys.exit("--elevation applies to ppi; an RHI sweeps elevation")
    if args.axis == "ppi" and args.azimuth is not None:
        sys.exit("--azimuth applies to rhi; a PPI sweeps azimuth")
    cfg = build_config(args.axis, args)

    if args.file:
        pairs = sweep_pairs(args.file, cfg, args.max_pairs)
        label = f"{os.path.basename(args.file)}  (sweep pairs)"
        loaded = pairs
    else:
        if args.rate is None:
            sys.exit("--rate is required unless --file is given "
                     "(try 0.25 for PICASSO RHIs, 1.0 for PICASSO PPIs)")
        base = args.path or os.path.join(args.root, args.campaign, "L1")
        paths = list_files(base, args.axis, args.start, args.end)
        if not paths:
            sys.exit(f"no {args.axis} files under {base}")
        fixed = args.azimuth if args.axis == "rhi" else args.elevation
        scans = select_scans(paths, cfg, args.rate, fixed)
        pairs = find_pairs(scans, cfg, args.same_direction,
                           across_volumes=args.across_volumes)
        name = "az" if args.axis == "rhi" else "el"
        at = "" if fixed is None else f" {name} {fixed:g}"
        where = os.path.basename(args.path.rstrip("/")) if args.path \
            else args.campaign
        label = (f"{where} {args.axis}{at} at {args.rate:g} deg/s"
                 f"{'  [same-direction control]' if args.same_direction else ''}")
        print(f"{len(paths)} files, {len(scans)} matching scans, "
              f"{len(pairs)} pairs")
        loaded = None

    per_pair, rows, nulls, rate_used = [], [], [], args.rate or 0.0
    for pair in pairs:
        if len(per_pair) >= args.max_pairs:
            break
        if loaded is None:
            forward = read_scan(pair[0]["path"], cfg)
            backward = read_scan(pair[1]["path"], cfg)
        else:
            forward, backward = pair
        if forward is None or backward is None:
            continue
        if abs(abs(forward["rate"]) - abs(backward["rate"])) > cfg["rate_tol"]:
            continue
        got = pair_differences(forward, backward, cfg)
        if len(got) < cfg["min_targets"]:
            continue
        value = float(np.median([r[2] for r in got]))
        per_pair.append(value)
        rows.extend(got)
        rate_used = 0.5 * (abs(forward["rate"]) + abs(backward["rate"]))
        if not args.quiet:
            tag = os.path.basename(forward["path"]).split("_")[2] \
                if loaded is None else f"sweep pair {len(per_pair)}"
            print(f"   {tag}: {value:+.4f} deg from {len(got)} targets")
        if args.null and len(nulls) < 2:
            nulls.append((synthetic_null(forward, backward, cfg, 0.0),
                          synthetic_null(forward, backward, cfg, 0.05)))

    report(label, args.axis, rate_used, per_pair, rows, args)

    def fmt(value):
        return "n/a" if value is None else f"{value:+.4f}"

    for zero, fifty in nulls:
        print(f"   null test: truth +0.0000 -> {fmt(zero)} ;  "
              f"truth +0.0500 -> {fmt(fifty)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
