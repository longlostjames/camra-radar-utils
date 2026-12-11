#!/usr/bin/env python
"""Pool clutter pointing pairs across many days and regress against scan rate.

``pointing_check.py`` answers "what is the residual on this day, at this scan
rate".  It takes a single rate and divides the pooled median by it, so it is
only meaningful when every pair in the run really does share that rate.
DYMECS does not oblige: within one day the RHIs run anywhere from 0.2 to 0.5
deg/s and the dwell varies from file to file, and widening ``--rate-tol``
enough to collect a useful number of pairs quietly mixes rates that differ by
a factor of two.  (``pointing_check`` then normalises the pooled number by the
*last* pair's rate, which is not any kind of average.)

This keeps every pair separate instead.  For each pair it records the
displacement, the mean |scan rate| of the two scans and the median dwell, and
fits

    displacement = 2 * tau * rate  (+ c)

across the lot.  ``tau`` is the residual timing error in seconds, shared by
every pair; ``c`` catches anything that does not scale with rate and should
come out at zero.  Fitting rather than averaging is what makes pairs at
different rates poolable, and the slope is the whole test: a real timing
error scales with rate, a geometric one does not.

The per-pair table also carries the dwell, so the fit can be repeated within
dwell bands to test whether the residual tracks the acquisition
configuration -- which is the question DYMECS actually poses, two
configurations having been interleaved day by day through the campaign.

    python pointing_survey.py rhi --days dymecs_longdwell_days.txt \\
        --root <...>/dymecs/L1_v1.1.0 --out longdwell_rhi.csv
    python pointing_survey.py rhi --days ... --same-direction   # control
"""

import argparse
import os
import sys

import numpy as np

import pointing_check as pc


def pairs_for_day(day_dir, axis, cfg, same_direction, max_pairs):
    """Per-pair measurements from one day directory."""
    paths = pc.list_files(day_dir, axis, None, None)
    if not paths:
        return []
    # rate=None: take every scan, and let the fit sort the rates out.
    scans = pc.select_scans(paths, cfg, None, None)
    pairs = pc.find_pairs(scans, cfg, same_direction, across_volumes=True)
    out = []
    for pair in pairs:
        if len(out) >= max_pairs:
            break
        forward = pc.read_scan(pair[0]["path"], cfg)
        backward = pc.read_scan(pair[1]["path"], cfg)
        if forward is None or backward is None:
            continue
        rf, rb = abs(forward["rate"]), abs(backward["rate"])
        # The two members must share a rate or their difference is not a
        # displacement, it is a comparison of two different displacements.
        if abs(rf - rb) > cfg["rate_tol"]:
            continue
        got = pc.pair_differences(forward, backward, cfg)
        if len(got) < cfg["min_targets"]:
            continue
        out.append(dict(
            day=os.path.basename(day_dir.rstrip("/")),
            stamp=pair[0]["stamp"],
            diff=float(np.median([r[2] for r in got])),
            rate=0.5 * (rf + rb),
            dwell=0.5 * (forward["dwell"] + backward["dwell"]),
            fixed=0.5 * (pair[0]["fixed"] + pair[1]["fixed"]),
            targets=len(got),
        ))
    return out


def fit(rows, intercept=True):
    """Least squares displacement = 2*tau*rate (+ c).

    Returns (tau, tau_err, c, c_err) in seconds and degrees.
    """
    if len(rows) < (3 if intercept else 2):
        return None
    rate = np.array([r["rate"] for r in rows])
    diff = np.array([r["diff"] for r in rows])
    design = np.column_stack([2.0 * rate] + ([np.ones_like(rate)]
                                             if intercept else []))
    coef, *_ = np.linalg.lstsq(design, diff, rcond=None)
    resid = diff - design @ coef
    dof = len(rows) - design.shape[1]
    if dof <= 0:
        return None
    # Scale the covariance by the observed scatter: the per-pair errors are
    # not known a priori and the pair-to-pair spread is the honest estimate.
    cov = (resid @ resid / dof) * np.linalg.inv(design.T @ design)
    err = np.sqrt(np.diag(cov))
    if intercept:
        return coef[0], err[0], coef[1], err[1]
    return coef[0], err[0], 0.0, 0.0


def summarise(label, rows):
    if not rows:
        print(f"{label}: no pairs")
        return
    rate = np.array([r["rate"] for r in rows])
    diff = np.array([r["diff"] for r in rows])
    dwell = np.array([r["dwell"] for r in rows])
    print(f"\n{label}")
    print(f"   {len(rows)} pairs from {len(set(r['day'] for r in rows))} days")
    print(f"   rate  {rate.min():.3f} .. {rate.max():.3f} deg/s"
          f"   dwell {np.nanmin(dwell):.3f} .. {np.nanmax(dwell):.3f} s")
    print(f"   displacement  {np.mean(diff):+.4f} "
          f"+/- {np.std(diff, ddof=1)/np.sqrt(len(diff)):.4f} deg"
          f"   (median {np.median(diff):+.4f})")
    got = fit(rows, intercept=True)
    if got:
        tau, tau_err, c, c_err = got
        print(f"   fit   tau = {tau*1000:+7.1f} +/- {tau_err*1000:.1f} ms"
              f"    offset = {c:+.4f} +/- {c_err:.4f} deg")
    got = fit(rows, intercept=False)
    if got:
        print(f"   fit   tau = {got[0]*1000:+7.1f} +/- {got[1]*1000:.1f} ms"
              f"    (no offset term)")


def by_band(rows, key, edges, unit):
    for lo, hi in zip(edges[:-1], edges[1:]):
        band = [r for r in rows if lo <= r[key] < hi]
        if len(band) >= 4:
            summarise(f"  {key} {lo:g}-{hi:g} {unit}", band)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("axis", choices=("rhi", "ppi"))
    p.add_argument("--root", required=True,
                   help="directory holding the <YYYYMMDD> day directories")
    p.add_argument("--days", help="file listing days, one YYYYMMDD per line")
    p.add_argument("--day", action="append", default=[],
                   help="a single day; repeatable")
    p.add_argument("--same-direction", action="store_true",
                   help="control run: pairs travelling the same way, which "
                        "must fit a slope of zero")
    p.add_argument("--max-pairs", type=int, default=40,
                   help="cap per day (default: %(default)s)")
    p.add_argument("--rate-tol", type=float, default=0.03,
                   help="how closely the two members of a pair must agree "
                        "on rate, deg/s (default: %(default)s)")
    p.add_argument("--max-gap-s", type=float,
                   help="how far apart in time the two members of a pair "
                        "may be, seconds.  Clutter is static, so a wide "
                        "gap costs only whatever the propagation did in "
                        "between; widening it is often the only way to get "
                        "a useful number of pairs out of a sparse day.")
    p.add_argument("--min-dbz", type=float)
    p.add_argument("--range", type=float, nargs=2, metavar=("LO", "HI"))
    p.add_argument("--out", help="write the per-pair table here as CSV")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)

    cfg = dict(pc.AXIS_DEFAULTS[args.axis])
    cfg["rate_tol"] = args.rate_tol
    if args.max_gap_s is not None:
        cfg["max_gap_s"] = args.max_gap_s
    if args.min_dbz is not None:
        cfg["min_dbz"] = args.min_dbz
    if args.range is not None:
        cfg["range_km"] = tuple(args.range)

    days = list(args.day)
    if args.days:
        with open(args.days) as handle:
            days += [line.strip() for line in handle
                     if line.strip() and not line.startswith("#")]
    if not days:
        sys.exit("give --days or --day")

    rows = []
    for day in days:
        day_dir = os.path.join(args.root, day)
        if not os.path.isdir(day_dir):
            continue
        got = pairs_for_day(day_dir, args.axis, cfg,
                            args.same_direction, args.max_pairs)
        rows.extend(got)
        if not args.quiet and got:
            rate = np.array([r["rate"] for r in got])
            diff = np.array([r["diff"] for r in got])
            dwell = np.array([r["dwell"] for r in got])
            print(f"{day}  {len(got):3d} pairs  "
                  f"rate {rate.min():.3f}-{rate.max():.3f}  "
                  f"dwell {np.nanmedian(dwell):.3f}  "
                  f"median diff {np.median(diff):+.4f}")

    tag = "same-direction control" if args.same_direction else "opposed pairs"
    summarise(f"{args.axis} {tag}, all days", rows)
    by_band(rows, "dwell", [0.0, 0.14, 0.19, 0.25, 0.40], "s")
    by_band(rows, "rate", [0.0, 0.25, 0.35, 0.45, 0.8, 2.0], "deg/s")

    if args.out:
        with open(args.out, "w") as handle:
            handle.write("day,stamp,fixed,rate,dwell,targets,diff\n")
            for r in rows:
                handle.write(f"{r['day']},{r['stamp']},{r['fixed']:.2f},"
                             f"{r['rate']:.4f},{r['dwell']:.4f},"
                             f"{r['targets']},{r['diff']:.4f}\n")
        print(f"\nwrote {len(rows)} pairs to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
