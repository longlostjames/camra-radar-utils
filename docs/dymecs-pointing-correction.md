# CAMRa antenna pointing in DYMECS: a half-dwell error, and its correction

**Status:** finding confirmed; correction implemented, reprocessing complete
and verified against ground clutter across all 89 days.
**Date:** 2026-12-09.
**Affects:** DYMECS CAMRa L1 v1.0.0 and v1.1.0 (2011–2012). Other campaigns
are unaffected by this particular defect, though see "Loose ends".

---

## Summary

The antenna azimuth and elevation recorded in the DYMECS CAMRa L1 products
are rotated slightly in the direction the dish was travelling. The error
reverses sign when the scan reverses, so successive sweeps of a volume
disagree with one another. It is largest on the scans that used a long
dwell: up to about 0.13° per sweep on the long-dwell PPIs, which means
adjacent sweeps of the same volume can disagree by up to 0.27° — close to a
full 0.28° beamwidth. On the short-dwell scans, which are the majority, the
error is negligible.

The cause is a mistaken assumption about the raw data. The processing
assumed the antenna angle written in a raw CAMRa file refers to the **end**
of the dwell, and therefore shifted it back by half a dwell to the dwell
centre, which is what CfRadial requires. For DYMECS that is wrong: the raw
angles are **already at the dwell centre**, so the half-dwell shift was
applied on top of a centring the data already had.

Every other CAMRa campaign checked does stamp the angle at the end of the
dwell, so the assumption is correct there. DYMECS alone is the exception.

The fix is to drop the half-dwell term for DYMECS and apply only a small
residual offset of −7.6 ms (elevation) and −9.6 ms (azimuth). This is being
released as DYMECS L1 **v1.2.0**.

---

## Background: what the correction is for

CAMRa records one ray per dwell. The raw file gives a timestamp and an
antenna angle for each ray, and the convention for both matters, because
the dish is moving while the samples are being integrated. CfRadial asks
for the angle and time at the *centre* of the ray's sampling interval.

The processing therefore shifts the recorded angle backwards along the scan
by some amount of time multiplied by the scan rate:

```
angle  -=  (0.5 * ray_duration + duration_offset) * scan_rate
```

The `0.5 * ray_duration` term moves an end-of-dwell angle to the dwell
centre. The `duration_offset` term is a small correction for the fact that
the antenna encoder is read slightly before the ray record is closed; it is
negative, and had been measured at roughly −60 to −70 ms for several
campaigns.

If the raw angle is already at the dwell centre, the first term should not
be there at all.

## How the error was found

It was first visible by eye. While working on the quicklook browser for the
reprocessed data, PPIs from 2011-03-10 looked wrong — features in the
low-level reflectivity field did not line up between sweeps in a way that
suggested the pointing, rather than the meteorology.

The confirmation came from ground clutter, used as a fixed target. Clutter
does not move, so it must appear at the same angle in every scan that
crosses it. If the recorded angles carry a timing error, the clutter appears
displaced along the direction of travel by

```
displacement = timing error × scan rate
```

and the displacement reverses when the scan direction reverses. Differencing
a pair of scans taken in opposite directions over the same clutter therefore
isolates the timing error:

```
difference = 2 × timing error × scan rate
```

A static pointing error — encoder offset, axis tilt, misalignment — affects
both scans of the pair identically and cancels in the difference, which is
what makes the test specific to timing rather than to pointing in general.

Clutter peak positions are found by least-squares fit of a Gaussian to the
native angle samples of a single range gate. No interpolation onto a finer
grid is used, deliberately: the rays sample the clutter only about three
times across the 0.28° beam, and an interpolating estimator is then
sensitive to where the ray grid happens to fall relative to the peak, which
produces a spurious, apparently angle-dependent signal.

## The measurement that identified the cause

Earlier clutter work had measured a residual on individual days and quoted
it as a readout latency. The thing that had not been done was to ask what
the residual is *proportional to*, which is what identifies the cause.

Each clutter pair was converted to an implied timing residual,
`τ = displacement / (2 × rate)`, and τ was regressed against the dwell.
Three candidate explanations predict different slopes:

| slope | explanation | fixable by an offset? |
|---|---|---|
| 0 | a fixed readout latency — the half-dwell term is right | yes |
| 0.5 | the half-dwell term is spurious | no |
| 1 | the raw angle is at the dwell *start*, not the end | no |

DYMECS spans dwells from 0.055 to 0.26 s, which is what makes the question
answerable at all. Results:

| data | pairs | days | τ-vs-dwell slope |
|---|---|---|---|
| DYMECS RHI | 908 | 58 | **+0.498 ± 0.034** |
| DYMECS PPI | 203 | 47 | **+0.483 ± 0.032** |
| DYMECS same-direction control | 460 | — | +0.00 ± 0.02 |
| WOEST RHI, 2023-06-21/22 | 22 | 2 | **+0.004 ± 0.054** |

Both DYMECS axes give 0.5 to within half a standard error — 14σ from 0 and
15σ from 1. Measured independently on elevation and azimuth, which rules
out anything mechanical or specific to one axis.

Broken down by dwell, the residual in the v1.1.0 product is:

| dwell | RHI residual | PPI residual |
|---|---|---|
| 0.115 s | −6.7 ± 1.0 ms | +0.8 ± 0.7 ms |
| 0.174 s | +43.8 ± 7.8 ms | +37.4 ± 3.1 ms |
| 0.23 s | +60.9 ± 6.7 ms | +66.4 ± 5.7 ms |

### The controls

Two controls matter, and both are clean.

**Same-direction pairs.** Pairing scans that travel the *same* way must
difference to zero, since the displacement does not reverse. Over 460 such
pairs — spanning a 22× range of scan rate and a 7× range of dwell — the
slope is 0.00 ± 0.02 and every dwell band is flat to within a few
milliseconds. The estimator is not manufacturing the signal.

**WOEST.** If the half-dwell term were simply wrong in the code, every
campaign would show slope 0.5. WOEST on 2023-06-21 runs *both* 0.219 s and
0.422 s dwells, at the same 0.5°/s scan rate, on the same day. Its residual
does not move with dwell at all (+18.8 ± 2.3 ms at 0.219 s, +21.2 ± 6.5 ms
at 0.422 s). So the half-dwell term is right for WOEST and wrong for
DYMECS: this is a property of the DYMECS acquisition, not a bug in the
correction.

## Why it went unnoticed for so long

Two reasons, and they compound.

**At the commonest DYMECS dwell the error nearly cancels.** At 0.115 s the
spurious half-dwell term contributes +57.5 ms, and the tuned
`duration_offset` values were −72 ms (RHI) and −66 ms (PPI). The net is
−14.5 and −8.5 ms, which is within a few milliseconds of the correct −7.6
and −9.6. The three days v1.1.0 was run on for verification, plus the
20120403 reproducibility check, were all 0.115 s.

**A single-dwell measurement cannot tell a latency from half a dwell.** Any
campaign observed at one dwell will return some number, and that number will
be interpreted as a latency. 0.5 × 0.115 = 57 ms, which is most of the
"~60–70 ms readout lag" that had been quoted as consistent across campaigns.
The consistency was partly an artefact of every campaign being measured at
one dwell.

It is also worth stressing that **this is a dwell effect, not a date
effect.** It is tempting to read it as "2011 is broken, 2012 is fine", and
that is wrong: the 0.115 s days of 2011 are fine and the long-dwell days of
2012 are not. Several days mix dwells internally. Any fix therefore has to
key off the ray duration recorded in each file, never the date.

## What changes in v1.2.0

A new `angle_at_ray_centre` flag in the processing drops the half-dwell
term, so for DYMECS the shift becomes simply `offset × scan_rate`, with
`offset` = −0.0076 s for RHI and −0.0096 s for PPI. These two agree with
each other to about 1.3σ, as they should if they reflect a single property
of the acquisition system.

Deliberately unchanged:

- **All other campaigns.** The flag defaults off, so WOEST, PICASSO,
  CCREST-M and KASBEX are untouched and every existing product version
  reproduces exactly as before.
- **Ray timestamps.** The clutter test is purely angular; it establishes
  where the *angle* sits within the dwell and says nothing about the `time`
  variable. No independent handle on the raw time convention was found —
  the filename stamp does not mark the scan start, the `dish_time` variable
  is on a free-running clock offset by whole seconds, and the DYMECS and
  WOEST raw headers declare identical conventions (both say "at the start
  of the beamwidth", which measurement contradicts for both). Changing the
  time handling would therefore be a guess, and v1.2.0 keeps v1.1.0's.
- **Noise levels**, which are inherited from v1.1.0 rather than
  re-estimated, so that v1.2.0 differs from v1.1.0 by geometry alone.

One thing that is not a pointing change went in alongside, because the
reprocessing exposed it. Seven DYMECS days hold nothing but low PPIs, and
a PPI cannot measure its own noise — the estimator samples above 14 km and
at a few degrees elevation no gate in range reaches that high. With no RHI
on the same day to pool from, those 44 scans had been going out with the
noise floor still in them, in every version. v1.2.0 takes the noise from
the nearest day that has it, which for five of the seven is the day before
or after and at worst is eight days away.

That is a smaller approximation than it sounds. Measured over the 81
DYMECS days carrying usable noise, the per-day median spans only 0.64 dB
across the whole 18-month campaign, the scatter within a single day is
0.029 dB, and the change from one day to the next is a median of 0.020 dB
— less than the within-day scatter that same-day pooling already accepts.
At a week it is 0.040 dB.

## Verifying that the correction works

The identical clutter analysis was re-run on the finished v1.2.0 product,
over all 89 days — the same measurement that found the defect, so the
before and after are like for like.

**Elevation**, 955 pairs over 61 days:

| dwell | v1.1.0 | v1.2.0 |
|---|---|---|
| 0.115 s | −6.6 ± 1.0 ms | −0.8 ± 1.0 ms |
| 0.174 s | +43.8 ± 7.8 ms | −1.4 ± 5.9 ms |
| 0.227 s | +60.9 ± 6.7 ms | +23.7 ± 6.8 ms |
| τ-vs-dwell slope | **+0.498 ± 0.034** | **+0.083 ± 0.034** |
| long-dwell displacement | 0.0344° | 0.0143° |

**Azimuth**, 258 pairs over 58 days:

| dwell | v1.1.0 | v1.2.0 |
|---|---|---|
| 0.115 s | +0.8 ± 0.7 ms | −0.9 ± 0.7 ms |
| 0.174 s | +37.4 ± 3.1 ms | −6.3 ± 2.7 ms |
| 0.231 s | +59.1 ± 7.4 ms | +4.3 ± 8.0 ms |
| τ-vs-dwell slope | **+0.483 ± 0.032** | **−0.016 ± 0.030** |
| long-dwell displacement | 0.1159° | 0.0232° |

The dwell dependence that was the defect is gone from both axes. Azimuth
is completely flat, every band consistent with zero. The campaign-wide
residual is −0.3 ± 1.2 ms on elevation and −0.9 ± 0.9 ms on azimuth.

Same-direction controls, which must difference to zero: slope
+0.021 ± 0.042 and overall −4.7 ± 2.2 ms on elevation; +0.048 ± 0.019 and
+0.7 ± 0.6 ms on azimuth. The elevation control sitting about 5 ms below
zero is a fair statement of the floor of this method — roughly 0.002° at a
typical RHI rate — rather than anything in the product.

Elevation keeps +23.7 ± 6.8 ms at the longest dwell. That is not a
surviving half-dwell term: broken down by day it is not one number but
fifteen, ranging from −7.0 ± 15.1 ms on 20110622 to +84.4 ± 13.2 ms on
20110310, with several long-dwell days already at zero. The scatter
between those days is 28.9 ms, matching the 20.9 ms of day-to-day
variability measured independently on v1.1.0 and described below. Only 15
days use the long dwell and they happen to include most of the
high-residual ones, so that band inherits a day-selection bias rather than
a geometric error.

### Day-to-day variability

Establishing that exposed something separate and pre-existing: the required
shift on the elevation axis **varies from day to day with a standard
deviation of about 21 ms**, ranging from −83 to +41 ms across the 50 days
with enough clutter pairs to measure. The azimuth axis is much steadier,
with a spread of about 6 ms.

No single constant can remove that, and v1.2.0 does not try to. At a
typical 0.4°/s RHI rate, 21 ms is about 0.008° — well inside the beamwidth,
and an order of magnitude smaller than the half-dwell error this release
corrects — but on the worst days it reaches roughly 0.03°. Whether this is
genuine day-to-day behaviour of the antenna or a limitation of the clutter
measurement has not been established.

## What this means if you have used earlier DYMECS data

- **v1.0.0 and v1.1.0 angles are rotated along the scan direction**, by up
  to ~0.03° on long-dwell RHIs and ~0.13° on long-dwell PPIs, and by a
  negligible amount on 0.115 s dwell scans (the majority of the campaign).
- **The error reverses with scan direction**, so the practical symptom is
  that alternate sweeps of a volume disagree, by up to ~0.27° in the worst
  case. Analyses that composite or difference successive sweeps are the most
  exposed; those using a single sweep at a time are much less so.
- **Reflectivities and other moments are unchanged.** Only the angle
  coordinates move.
- To know whether a particular file is affected, look at its ray duration:
  the error in the v1.1.0 angles is
  `(0.5 × ray_duration − 0.064) × scan_rate` for RHI and
  `(0.5 × ray_duration − 0.056) × scan_rate` for PPI, which is near zero at
  0.115 s and grows from there. For v1.0.0 substitute the offsets that
  version used, −0.050 and −0.118.

## Loose ends

These were found in passing and are **not** addressed by v1.2.0:

- **WOEST RHI.** The same analysis gives a residual of +20.6 ± 4.7 ms in
  the released WOEST product, implying `duration_offset` should be −0.0706
  rather than the −0.050 used. This is a genuine ~0.01° error in a released
  product and has not been acted on.
- **PICASSO** shows +69 ms at zero offset, consistent with the same ~70 ms
  end-of-dwell latency as WOEST — i.e. consistent with the half-dwell term
  being correct for PICASSO too.
- **The raw `time` convention for DYMECS** remains untested, as above.
- **Day-to-day variability on the elevation axis** (~21 ms sd), described
  above, is not corrected and not explained.

## Reproducing the analysis

Three scripts in the repository, all runnable standalone:

- `pointing_check.py` — the original per-day clutter measurement. Answers
  "what is the residual on this day at this scan rate". Note that it takes a
  single scan rate and normalises by it, so widening `--rate-tol` far enough
  to collect many pairs will quietly mix rates and the pooled number stops
  meaning anything.
- `pointing_survey.py` — pools individual pairs across many days, recording
  each pair's own rate and dwell rather than collapsing a day to one number.
  Writes a CSV.
- `pointing_fit.py` — fits the competing models to that CSV, including the
  τ-vs-dwell regression that identifies the cause.

Typical use:

```
python pointing_survey.py rhi --root <L1 tree> --days <day list> \
    --max-pairs 20 --out pairs.csv
python pointing_survey.py rhi --root <L1 tree> --days <day list> \
    --max-pairs 20 --same-direction --out control.csv
python pointing_fit.py pairs.csv --applied-offset -0.072
python pointing_fit.py control.csv --applied-offset -0.072
```

Always run the same-direction control alongside. It is the thing that
distinguishes a real direction-reversing error from an artefact of the peak
estimator, and it costs nothing.
