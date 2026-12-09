#!/usr/bin/env python
"""Fit the pooled clutter pair table written by ``pointing_survey.py``.

The question is not only "how big is the residual" but "what is it
proportional to", because that is what says where it comes from.  DYMECS
makes the distinction answerable and also awkward: the acquisition holds
the *angular step per ray* roughly fixed and varies the dwell, so the scan
rate is very nearly step/dwell and the candidate explanations are
correlated with one another.  Three to separate:

    timing      displacement = 2 * tau * rate          (seconds)
    indexing    displacement = 2 * k * step            (rays)
    mechanical  displacement = 2 * b                   (degrees, constant)

A timing error is what the processing corrects and what changing
``duration_offset`` would fix.  An indexing error -- the angle of ray i
belonging to ray i+1 -- scales with the ray spacing instead, and is not
fixable by any offset.  A mechanical one, gearbox backlash or encoder
hysteresis, reverses with direction like the other two but does not scale
with anything; it is also not fixable by an offset.

Each is fitted alone and then all three together, and the one-parameter
fits are compared on residual scatter.  Where the predictors are nearly
collinear the joint fit will not separate them and says so through its
error bars -- that is information too, and better than a single number
quoted without it.
"""

import argparse
import sys

import numpy as np


def load(path):
    rows = []
    with open(path) as handle:
        header = handle.readline().strip().split(",")
        for line in handle:
            bits = line.strip().split(",")
            if len(bits) != len(header):
                continue
            row = dict(zip(header, bits))
            for key in ("fixed", "rate", "dwell", "diff"):
                row[key] = float(row[key])
            row["targets"] = int(row["targets"])
            row["step"] = row["rate"] * row["dwell"]
            rows.append(row)
    return rows


MODELS = {
    "timing":   ("tau", "ms",  1000.0, lambda r: 2.0 * r["rate"]),
    "indexing": ("k",   "rays", 1.0,   lambda r: 2.0 * r["step"]),
    "mech":     ("b",   "deg",  1.0,   lambda r: 2.0 + 0.0 * r["rate"]),
}


def design(rows, names):
    return np.column_stack([[MODELS[n][3](r) for r in rows] for n in names])


def solve(rows, names):
    y = np.array([r["diff"] for r in rows])
    x = design(rows, names)
    dof = len(rows) - x.shape[1]
    if dof <= 0:
        return None
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    resid = y - x @ coef
    rms = float(np.sqrt(resid @ resid / len(rows)))
    cov = (resid @ resid / dof) * np.linalg.inv(x.T @ x)
    err = np.sqrt(np.diag(cov))
    return coef, err, rms


def show(rows, names, label=""):
    got = solve(rows, names)
    if got is None:
        return
    coef, err, rms = got
    bits = []
    for name, c, e in zip(names, coef, err):
        sym, unit, scale, _ = MODELS[name]
        bits.append(f"{sym} = {c*scale:+8.3f} +/- {e*scale:6.3f} {unit}")
    print(f"      {label:<22s} {'   '.join(bits):<58s} rms {rms:.4f} deg")


def report(rows, title):
    if len(rows) < 4:
        return
    rate = np.array([r["rate"] for r in rows])
    step = np.array([r["step"] for r in rows])
    diff = np.array([r["diff"] for r in rows])
    dwell = np.array([r["dwell"] for r in rows])
    print(f"\n{title}")
    print(f"   {len(rows)} pairs, {len(set(r['day'] for r in rows))} days;"
          f"  rate {rate.min():.2f}-{rate.max():.2f}"
          f"  dwell {dwell.min():.3f}-{dwell.max():.3f}"
          f"  step {step.min():.3f}-{step.max():.3f}")
    print(f"   displacement {diff.mean():+.4f}"
          f" +/- {diff.std(ddof=1)/np.sqrt(len(diff)):.4f} deg"
          f"   median {np.median(diff):+.4f}"
          f"   scatter {diff.std(ddof=1):.4f}")
    if np.ptp(rate) > 1e-6 and np.ptp(step) > 1e-6:
        print(f"   corr(rate, step) = {np.corrcoef(rate, step)[0, 1]:+.3f}"
              f"   (1.0 means the two models cannot be told apart here)")
    for name in ("timing", "indexing", "mech"):
        show(rows, [name], f"{name} alone")
    show(rows, ["timing", "mech"], "timing + mech")
    show(rows, ["timing", "indexing", "mech"], "all three")
    tau_vs_dwell(rows)
    required_shift(rows)


def required_shift(rows, applied_offset=None):
    """The shift the data actually wanted, as a constant in seconds.

    ``tau_vs_dwell`` says whether the residual tracks the dwell.  Where it
    does not -- where the right answer is a single number -- this is that
    number.  The processing applied ``S_app = 0.5*dwell + offset`` seconds
    of rotation, and the measured residual is what it got wrong, so the
    shift it should have applied is ``S_app - tau``.  Fitting a single
    constant ``c`` to

        displacement = 2 * rate * (S_app - c)

    gives it with one parameter and the tightest error bar available,
    rather than reading it off the intercept of a two-parameter line.

    ``c`` is what the whole correction should amount to.  A campaign whose
    raw angles are stamped at the end of the dwell wants c = -latency, a
    small negative number of order 0.07 s; one whose raw angles are already
    at the dwell centre wants c near zero, and for that campaign the
    ``0.5*ray_duration`` term has no business being there at all.
    """
    offset = _APPLIED if applied_offset is None else applied_offset
    rate = np.array([r["rate"] for r in rows])
    dwell = np.array([r["dwell"] for r in rows])
    diff = np.array([r["diff"] for r in rows])
    s_app = 0.5 * dwell + offset
    y = diff - 2.0 * rate * s_app
    x = (-2.0 * rate)[:, None]
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    resid = y - x @ coef
    dof = len(rows) - 1
    if dof <= 0:
        return
    err = float(np.sqrt((resid @ resid / dof)
                        * np.linalg.inv(x.T @ x)[0, 0]))
    # Which of these two lines to believe is settled by the tau-vs-dwell
    # slope printed above, and only by it.  Quoting either on its own is a
    # trap: the constant-shift fit forced onto a campaign whose correction
    # really is dwell-dependent returns the mean of 0.5*dwell over whatever
    # dwells happened to be in the sample, which looks like a measurement
    # and is not one.
    got = solve(rows, ["timing"])
    if got is not None:
        new = offset - got[0][0]
        print(f"      if slope ~ 0           keep the half-dwell term; "
              f"duration_offset {offset*1000:+.0f} -> {new*1000:+.1f} "
              f"+/- {got[1][0]*1000:.1f} ms")
    print(f"      if slope ~ 0.5         drop the half-dwell term; "
          f"constant shift c = {coef[0]*1000:+.1f} +/- {err*1000:.1f} ms")


_APPLIED = -0.072


def tau_vs_dwell(rows):
    """Regress the per-pair implied timing residual against the dwell.

    This is the sharpest statement of the convention question.  Dividing
    the displacement by 2*rate converts it to the time the angle stamp
    sits away from where the processing assumes it to be, and that number
    should not care about the dwell at all if the only thing wrong is a
    fixed readout latency.  Fitting

        tau = slope * dwell + intercept

    reads the answer off directly: slope 0 is a latency, slope 1 says the
    stamp is a whole dwell from where it is assumed to be -- the raw angle
    convention being start-of-ray where the processing takes it for
    end-of-ray -- and slope 0.5 says half a dwell, which is what applying
    the half-dwell centring term to angles that were already centred would
    produce.

    Pairs are weighted by rate, because a slow scan divides a displacement
    of fixed uncertainty by a smaller number and so carries a noisier tau.
    """
    dwell = np.array([r["dwell"] for r in rows])
    rate = np.array([r["rate"] for r in rows])
    if np.ptp(dwell) < 0.02 or len(rows) < 6:
        return
    tau = np.array([r["diff"] for r in rows]) / (2.0 * rate)
    x = np.column_stack([dwell, np.ones_like(dwell)])
    w = rate / rate.mean()
    xw, yw = x * w[:, None], tau * w
    coef, *_ = np.linalg.lstsq(xw, yw, rcond=None)
    resid = yw - xw @ coef
    dof = len(rows) - 2
    cov = (resid @ resid / dof) * np.linalg.inv(xw.T @ xw)
    err = np.sqrt(np.diag(cov))
    print(f"      tau vs dwell           slope = {coef[0]:+.3f} "
          f"+/- {err[0]:.3f} (0 = latency, 0.5 = half dwell, 1 = whole "
          f"dwell)\n"
          f"                             intercept = {coef[1]*1000:+.1f} "
          f"+/- {err[1]*1000:.1f} ms")
    for lo, hi in ((0.0, 0.14), (0.14, 0.20), (0.20, 0.25), (0.25, 9.9)):
        band = (dwell >= lo) & (dwell < hi)
        if band.sum() >= 4:
            t = tau[band]
            print(f"         dwell {np.median(dwell[band]):.3f} s "
                  f"({band.sum():3d} pairs, rate "
                  f"{rate[band].min():.2f}-{rate[band].max():.2f}): "
                  f"tau = {t.mean()*1000:+7.1f} +/- "
                  f"{t.std(ddof=1)/np.sqrt(band.sum())*1000:5.1f} ms")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", nargs="+")
    p.add_argument("--split-dwell", type=float, nargs="*",
                   default=[0.14, 0.20],
                   help="dwell band edges, seconds")
    p.add_argument("--min-targets", type=int, default=0)
    p.add_argument("--applied-offset", type=float, default=-0.072,
                   help="duration_offset the product was made with, s")
    args = p.parse_args(argv)

    rows = []
    for path in args.csv:
        rows.extend(load(path))
    globals()["_APPLIED"] = args.applied_offset
    rows = [r for r in rows if r["targets"] >= args.min_targets]
    if not rows:
        sys.exit("no rows")

    report(rows, f"all pairs ({', '.join(args.csv)})")
    edges = [0.0] + list(args.split_dwell) + [9.9]
    for lo, hi in zip(edges[:-1], edges[1:]):
        band = [r for r in rows if lo <= r["dwell"] < hi]
        if len(band) >= 4:
            report(band, f"dwell {lo:g}-{hi:g} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
