#!/usr/bin/env python
"""Per-day antenna backlash from ground clutter, by cross-correlation.

``pointing_survey.py`` asks whether the angle correction has a residual
*timing* error: it fits displacement = 2*tau*rate across pairs, so what
it can see is whatever scales with scan rate.  That is the right question
for a readout lag and the wrong one for backlash, which is a constant
angular offset taken up on reversal and so is invisible to a rate fit.

The two are separable because they behave differently across the
campaign, and the DYMECS PPIs show the second and not the first:

    timing      displacement = 2 * tau * rate      scales with rate
    indexing    displacement = 2 * k * step        scales with the step
    backlash    displacement = 2 * b               constant, per day

Method.  Ground clutter cannot move, so any difference between two scans
of the same ground is the antenna.  Two scans travelling opposite ways
are differenced; a static pointing error cancels and a direction-
reversing one doubles.  Rather than fitting Gaussians to the handful of
isolated clutter peaks a scan offers, the whole clutter field is
interpolated onto a fine angle grid and the two scans are correlated,
the peak refined by a parabola.  That is worth the trouble: on
2011-03-10 the Gaussian fitter yields 13 targets and a mean of
+0.034 +/- 0.033 deg, too noisy to call, where the correlation gives
+0.1176 deg against a same-direction control of +0.008 deg.

Validated by injecting known shifts into a real scan and recovering them
to 0.0001 deg, and by presenting one scan's rays in reverse storage
order, which must and does return exactly zero.

Same-direction pairs are measured too and must come out at zero; they
are the floor the opposed numbers have to beat, and they absorb anything
the weather, the interpolation or the clutter itself contributes.

    python backlash_survey.py ppi --days dymecs_v1.1.0_all_dates.txt \\
        --root <...>/dymecs/L1_v1.2.0 --out backlash_ppi.csv
    python backlash_survey.py rhi --days ... --out backlash_rhi.csv
"""

import argparse
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np

try:
    import netCDF4 as nc
except ImportError:                                  # pragma: no cover
    sys.exit("backlash_survey needs netCDF4")


AXIS = {
    "ppi": dict(angle="azimuth", fixed="elevation", wrap=360.0,
                grid_step=0.02, range_km=(2.0, 25.0), min_span=60.0,
                min_overlap=20.0, erode=1.0),
    # A fixed grid, not one per scan: elevation does not wrap, so two
    # scans covering different spans would otherwise build grids of
    # different length and could not be correlated at all.
    "rhi": dict(angle="elevation", fixed="azimuth", wrap=None,
                grid_step=0.02, range_km=(5.0, 30.0), min_span=5.0,
                grid_range=(-5.0, 95.0),
                # An RHI sweeps 15-20 deg, not 360, so the overlap it can
                # offer and the margin worth eroding are both far smaller.
                min_overlap=8.0, erode=0.3),
}
# Two scans are the same cut only if the axis they are not sweeping
# agrees; clutter at one azimuth says nothing about clutter at another.
MAX_FIXED_DIFF = 0.2
MAX_RATE_DIFF = 0.05
MAX_GAP_S = 7200.0
MIN_CORR = 0.5
MAX_LAG_DEG = 0.6


def canonical_files(day_dir, axis):
    """CfRadial output only.

    Some day directories also hold per-sweep intermediates named
    radar-camra_*_<axis>-raw_<axis>.nc.  Those are the same scans over
    again and would pair with themselves, reading as a perfect zero and
    flattering the control.

    The prefix is wildcarded because DYMECS-era files are published as
    cfarr-radar-camra-1, CAMRa having been CFARR's before 01/04/2014,
    while later campaigns are ncas-radar-camra-1.  ``-1_cao_`` is what
    keeps the intermediates out: they have neither part.
    """
    pattern = os.path.join(day_dir, f"*-radar-camra-1_cao_*_{axis}_l1_*.nc")
    return sorted(glob.glob(pattern))


def load(path, cfg):
    """One scan as a clutter profile against the swept angle."""
    with nc.Dataset(path) as ds:
        if cfg["angle"] not in ds.variables:
            return None
        angle = np.asarray(ds[cfg["angle"]][:], float)
        fixed = np.asarray(ds[cfg["fixed"]][:], float)
        times = np.asarray(ds["time"][:], float)
        rng = np.asarray(ds["range"][:], float) / 1000.0
        if angle.size < 150:
            return None
        if cfg["wrap"]:
            unwrapped = np.unwrap(np.deg2rad(angle)) * 180.0 / np.pi
        else:
            unwrapped = angle
        span = abs(unwrapped[-1] - unwrapped[0])
        if span < cfg["min_span"]:
            return None
        step = float(np.median(np.diff(unwrapped)))
        dwell = float(np.median(np.diff(times)))
        if not step or not dwell:
            return None
        field = next((f for f in ("DBZ_H", "ZED_H", "dBZ") if f in ds.variables),
                     None)
        if field is None:
            return None
        data = np.ma.filled(np.ma.masked_invalid(ds[field][:]), np.nan)

    lo, hi = cfg["range_km"]
    gates = np.flatnonzero((rng >= lo) & (rng < hi))[::2]
    if gates.size < 20:
        return None
    data = np.asarray(data[:, gates], float)

    if cfg["wrap"]:
        a = angle % cfg["wrap"]
        grid = np.arange(0.0, cfg["wrap"], cfg["grid_step"])
    else:
        a = angle
        g0, g1 = cfg["grid_range"]
        if a.min() < g0 or a.max() > g1:
            return None
        grid = np.arange(g0, g1, cfg["grid_step"])
    order = np.argsort(a)
    linear = np.where(np.isfinite(data[order]), 10.0 ** (data[order] / 10.0), 0.0)
    prof = np.empty((grid.size, gates.size), np.float32)
    for col in range(gates.size):
        prof[:, col] = np.interp(grid, a[order], linear[:, col],
                                 period=cfg["wrap"])

    # Where a real ray actually sits, so a sector is never correlated
    # against ground it did not observe.
    idx = np.clip(np.round((a - grid[0]) / cfg["grid_step"]).astype(int),
                  0, grid.size - 1)
    cov = np.zeros(grid.size, bool)
    half = max(int(round(abs(step) / cfg["grid_step"])), 1)
    for shift_by in range(-half, half + 1):
        cov[np.clip(idx + shift_by, 0, grid.size - 1)] = True

    return dict(path=path, prof=prof, cov=cov, grid=grid, step=step,
                rate=step / dwell, dwell=dwell, span=span,
                fixed=float(np.median(fixed)), t0=float(times[0]),
                gate0=int(gates[0]), ngate=int(gates.size),
                stamp=(re.search(r"-(\d{6})_", os.path.basename(path)) or
                       re.search(r"(\d{6})", os.path.basename(path))).group(1))


def displacement(a, b, cfg):
    """Angular shift of b relative to a, in degrees, or None."""
    mask = a["cov"] & b["cov"]
    for _ in range(int(round(cfg["erode"] / cfg["grid_step"]))):
        mask &= np.roll(mask, 1) & np.roll(mask, -1)
    if mask.sum() < int(round(cfg["min_overlap"] / cfg["grid_step"])):
        return None, 0.0
    idx = np.flatnonzero(mask)
    size = a["grid"].size

    def unit(block):
        block = block - block.mean(axis=0)
        norm = np.sqrt((block ** 2).sum(axis=0))
        out = block / np.where(norm > 0, norm, 1.0)
        out[:, norm <= 0] = 0.0
        return out, int((norm > 0).sum())

    pa, live = unit(a["prof"][mask])
    lags = np.arange(-int(round(MAX_LAG_DEG / cfg["grid_step"])),
                     int(round(MAX_LAG_DEG / cfg["grid_step"])) + 1)
    score = np.empty(lags.size)
    for i, k in enumerate(lags):
        pb, _ = unit(b["prof"][(idx - k) % size])
        score[i] = float((pa * pb).sum())
    i = int(np.argmax(score))
    if not 0 < i < score.size - 1:
        return None, 0.0
    y0, y1, y2 = score[i - 1], score[i], score[i + 1]
    curve = y0 - 2 * y1 + y2
    if curve == 0:
        return None, 0.0
    lag = (lags[i] + 0.5 * (y0 - y2) / curve) * cfg["grid_step"]
    return lag, y1 / max(live, 1)


def pairs_for_day(day_dir, axis, cfg, max_scans):
    # Sample the whole day, not its first max_scans files.  Taking the
    # head biases a busy day's median towards the morning, and on
    # 2012-07-11 that was the difference between b = -0.043 deg from the
    # single pair the morning offers and +0.004 deg from three spread
    # across the day.
    paths = canonical_files(day_dir, axis)
    if len(paths) > max_scans:
        keep = np.unique(np.linspace(0, len(paths) - 1, max_scans).astype(int))
        paths = [paths[i] for i in keep]
    scans = []
    for path in paths:
        try:
            scan = load(path, cfg)
        except Exception:                            # noqa: BLE001
            scan = None
        if scan:
            scans.append(scan)
    rows = []
    for i in range(len(scans)):
        for j in range(i + 1, len(scans)):
            a, b = scans[i], scans[j]
            if a["gate0"] != b["gate0"] or a["ngate"] != b["ngate"]:
                continue
            if abs(a["fixed"] - b["fixed"]) > MAX_FIXED_DIFF:
                continue
            if abs(abs(a["rate"]) - abs(b["rate"])) > MAX_RATE_DIFF:
                continue
            if b["t0"] - a["t0"] > MAX_GAP_S:
                continue
            lag, corr = displacement(a, b, cfg)
            if lag is None or corr < MIN_CORR or abs(lag) > 0.9 * MAX_LAG_DEG:
                continue
            opposed = (a["rate"] > 0) != (b["rate"] > 0)
            # Always (decreasing - increasing), matching pointing_check.
            disp = (-lag if a["rate"] > 0 else lag) if opposed else lag
            rows.append(dict(
                stamp=f"{a['stamp']}/{b['stamp']}", opposed=opposed, disp=disp,
                rate=0.5 * (abs(a["rate"]) + abs(b["rate"])),
                dwell=a["dwell"], step=abs(a["step"]), fixed=a["fixed"],
                corr=corr))
    return rows


def summarise(rows):
    """Median displacement and a bootstrap error on it."""
    values = np.array([r["disp"] for r in rows])
    if values.size == 0:
        return np.nan, np.nan
    if values.size == 1:
        return float(values[0]), np.nan
    rng = np.random.default_rng(0)
    draws = rng.choice(values, size=(2000, values.size), replace=True)
    return float(np.median(values)), float(np.median(draws, axis=1).std(ddof=1))


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("axis", choices=sorted(AXIS))
    p.add_argument("--root", required=True)
    p.add_argument("--days")
    p.add_argument("--day", action="append", default=[])
    p.add_argument("--max-scans", type=int, default=60,
                   help="cap the scans read per day (default: %(default)s)")
    p.add_argument("--max-gap-s", type=float, default=MAX_GAP_S,
                   help="how far apart in time the two members of a pair "
                        "may be, seconds.  Clutter is static, so a wide gap "
                        "costs only whatever moved in between, and on a "
                        "sparse day it is the only way to get more than one "
                        "pair (default: %(default)s)")
    p.add_argument("--out")
    args = p.parse_args(argv)

    cfg = AXIS[args.axis]
    globals()["MAX_GAP_S"] = args.max_gap_s
    days = list(args.day)
    if args.days:
        with open(args.days) as handle:
            days += [line.strip() for line in handle
                     if line.strip() and not line.startswith("#")]
    if not days:
        sys.exit("give --days or --day")

    print(f"{'day':10s}{'n_opp':>6s}{'n_ctl':>6s}{'disp':>10s}{'err':>8s}"
          f"{'b':>9s}{'control':>10s}")
    out = []
    for day in days:
        day_dir = os.path.join(args.root, day)
        if not os.path.isdir(day_dir):
            continue
        rows = pairs_for_day(day_dir, args.axis, cfg, args.max_scans)
        opp = [r for r in rows if r["opposed"]]
        ctl = [r for r in rows if not r["opposed"]]
        disp, err = summarise(opp)
        cmed, _ = summarise(ctl)
        if not opp and not ctl:
            continue
        out.append(dict(day=day, n_opp=len(opp), n_ctl=len(ctl), disp=disp,
                        err=err, b=0.5 * disp, control=cmed,
                        rate=float(np.median([r["rate"] for r in rows])),
                        dwell=float(np.median([r["dwell"] for r in rows]))))
        print(f"{day:10s}{len(opp):6d}{len(ctl):6d}"
              f"{disp:+10.4f}{err:8.4f}{0.5*disp:+9.4f}{cmed:+10.4f}")

    if out:
        b = np.array([r["b"] for r in out if np.isfinite(r["b"])])
        c = np.array([r["control"] for r in out if np.isfinite(r["control"])])
        print(f"\n{len(out)} days")
        if b.size:
            print(f"  backlash b  mean {b.mean():+.4f} +/- "
                  f"{b.std(ddof=1)/np.sqrt(b.size):.4f}  "
                  f"median {np.median(b):+.4f}  sd {b.std(ddof=1):.4f}")
        if c.size:
            print(f"  control     mean {c.mean():+.4f} +/- "
                  f"{c.std(ddof=1)/np.sqrt(c.size):.4f}  "
                  f"median {np.median(c):+.4f}  sd {c.std(ddof=1):.4f}")
    if args.out:
        with open(args.out, "w") as handle:
            handle.write("day,n_opposed,n_control,displacement,error,"
                         "backlash,control,rate,dwell\n")
            for r in out:
                handle.write(f"{r['day']},{r['n_opp']},{r['n_ctl']},"
                             f"{r['disp']:.5f},{r['err']:.5f},{r['b']:.5f},"
                             f"{r['control']:.5f},{r['rate']:.4f},"
                             f"{r['dwell']:.4f}\n")
        print(f"\nwrote {len(out)} days to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
