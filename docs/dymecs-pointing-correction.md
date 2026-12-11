# CAMRa antenna pointing in DYMECS: two errors, and their corrections

**Status:** two separate defects, both now corrected. The half-dwell error
is confirmed, corrected and verified against ground clutter across all 89
days, and released as **v1.2.0**. The azimuth backlash is confirmed,
measured per day, corrected, and the whole 89-day campaign reprocessed as
**v1.3.0** and re-verified — the worst day falls from 0.120° to 0.002°.
**Date:** 2026-12-09.
**Affects:** the half-dwell error, DYMECS CAMRa L1 v1.0.0 and v1.1.0; the
backlash, those and v1.2.0 (2011–2012). Other campaigns are unaffected by
the half-dwell error; the backlash has not been looked for elsewhere. See
"Loose ends".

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

A **second, independent** error remains after that one is fixed: azimuth
backlash, a constant angular offset taken up when the drive reverses. It
too reverses with scan direction, but unlike the half-dwell error it does
not scale with scan rate, which is why the v1.2.0 verification — a fit of
residual against rate — could not see it. It varies from day to day with a
spread of 0.022°, reaching −0.120° on 2011-05-23 and about +0.06° on the
three March 2011 days. Correcting it per day is **v1.3.0**, which reduces
the expected residual direction-dependent pointing error to 0.008° — below
the 0.012° floor of the measurement that found it.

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
corrects — but on the worst days it reaches roughly 0.03°.

This was later established, on the azimuth axis at least, to be genuine
antenna behaviour rather than measurement noise: it is backlash, and
v1.3.0 corrects it per day. See *A second error: azimuth backlash* below.
The "about 6 ms" quoted here for azimuth is an artefact of expressing a
constant angular offset as a timing residual — divide a fixed angle by a
range of scan rates and it looks small and inconsistent rather than
constant. On the elevation axis the same analysis finds nothing above its
own noise floor.

## A second error: azimuth backlash (v1.3.0)

The day-to-day variability above turned out to be worth chasing, and on the
azimuth axis it is not measurement noise. It is **backlash**: a constant
angular offset taken up when the drive reverses, so the ground appears at
+b on a decreasing sweep and −b on an increasing one.

### Why v1.2.0's verification could not see it

Everything in `ANGLE_TIMING` is proportional to `scan_rate`. Backlash is
not, so no value of `duration_offset_ppi` can express it, and a fit of
residual against rate — which is exactly how v1.2.0 was verified — returns
zero for it. The campaign mean is also zero (+0.0008 ± 0.0031° as a
displacement), because b is as often negative as positive. A correct
campaign-wide verification and a substantial per-day error are entirely
compatible here.

### A sharper measurement

The Gaussian-peak method used for the half-dwell work fits the handful of
isolated clutter targets a scan offers, and on a single pair that is too
few. On 2011-03-10 it gives +0.034 ± 0.033° from 13 targets — consistent
with zero. `backlash_survey.py` instead interpolates the whole clutter
field onto a fine angle grid and correlates the two scans, refining the
peak with a parabola. The same pair gives **+0.1176°** against a
same-direction control of +0.008°.

It was validated by injecting known shifts into a real scan and recovering
them to 0.0001°, and by presenting one scan's rays in reverse storage
order, which returns exactly zero. Same-direction pairs are measured
throughout and are the floor the opposed numbers must beat.

### What it finds

Over 72 days, 61 with an opposed PPI pair:

| | sd | mean |
|---|---|---|
| opposed day medians | 0.0243° | +0.0008 ± 0.0031° |
| same-direction controls | 0.0124° | +0.0009 ± 0.0015° |

After removing the measurement contribution, the true spread of b is
**0.0222°**. Most days are well inside 0.02°; a few are not:

| day | pairs | b |
|---|---|---|
| 2011-05-23 | 33 | −0.1204 ± 0.0022° |
| 2011-03-30 | 1 | +0.0661° |
| 2011-03-18 | 1 | +0.0628° |
| 2011-03-10 | 8 | +0.0592 ± 0.0046° |
| 2011-06-15 | 2 | +0.0392 ± 0.0091° |
| 2012-05-11 | 54 | −0.0288 ± 0.0018° |

### The elevation axis needs nothing

The same method over 56 days gives b = +0.0054 ± 0.0015° with a
day-to-day scatter of 0.0100° against a control scatter of 0.0258°. The
signal is smaller than its own floor, so there is nothing to correct, and
v1.3.0 leaves elevation alone.

### The blanking sector is not a pointing reference

The transmitter blanking sector visibly moves between opposed scans, and
it is tempting to use that hard edge instead of fuzzy clutter. It must not
be used. It moves **the opposite way to the clutter** and by much more —
−0.106° on 2011-03-10 where the clutter moves +0.118°, and up to −0.32° at
2.08°/s. It also scales with scan rate, implying a lag of order 80 ms.

The radar system blocks the transmitter on its own clock, so the sector is
cut in time rather than on the ground, and lands further along whichever
way the dish is turning. A pointing error cannot move two ground-fixed
features in opposite directions; this one is not ground-fixed. Nothing in
v1.3.0 corrects it — the blanked rays hold no data to move — but note that
**the blanked sector's apparent azimuth extent is direction-dependent by up
to 0.3°**, so masking by nominal blanking azimuths will clip the wrong rays
on one direction and miss blanked rays on the other.

### What v1.3.0 applies

Each day's correction is its measured b **shrunk by its own uncertainty**,
`b × s²/(s² + σ²)` with s = 0.0222° the population spread. A day resting on
54 pairs keeps 99.9% of its value; one resting on a single pair keeps 29%.
This is better than either alternative:

| rule | residual pointing error |
|---|---|
| apply nothing | 0.0222° |
| apply the raw measurement | 0.0099° |
| hard threshold at 2σ | 0.0108° |
| **shrink by uncertainty** | **0.0079°** |

A hard threshold discards real signal on small but well-measured days; the
raw measurement injects noise on the single-pair days. Shrinkage avoids
both and needs no arbitrary cut.

The correction is applied as `azimuth += b × sign(sweep)`, taking the sign
of the sweep as a whole rather than of each ray. It removes the
direction-reversing half of the error and leaves any static offset
untouched — an opposed-pair method is blind to a static offset and must not
pretend otherwise.

**Days with no opposed pair get zero, not a neighbour's value.** Noise
levels drift slowly and can be borrowed across a fortnight; b does not, and
consecutive days differ by more than the campaign spread, so borrowing
would import noise rather than reduce it. Eleven of the 72 days are in this
position.

### Verifying the reprocessed tree

The whole campaign — 89 days, 25,009 scans — was reprocessed to v1.3.0 and
the same correlation measurement run again against the output. Repeating a
measurement on data corrected using that measurement is an *in-sample*
test, so it cannot confirm the 0.0079° figure above; what it can do, and
does, is confirm the correction was applied with the right sign and
magnitude. An inverted sign would have tripled the residual to ~0.066°
rather than shrinking it.

| | v1.2.0 | v1.3.0 |
|---|---|---|
| rms b over 61 measurable days | 0.0241° | 0.0044° |
| worst day (2011-05-23) | −0.1204° | −0.0015° |
| worst remaining residual | — | 0.0192° |
| same-direction control scatter | 0.0124° | 0.0122° |

The control scatter is unchanged, as it must be: the correction is applied
with the sign of the sweep, so it cancels exactly between two scans going
the same way and can neither help nor harm them.

The pattern across days is the shrinkage working as designed. Days resting
on many pairs are nulled outright — 2011-05-23 from 33 pairs to −0.0015°,
2012-05-11 from 54 pairs to −0.0010°. Days resting on one pair keep a
deliberate residual, because only part of their measurement was trusted:
2011-03-30 was measured at +0.0661°, had +0.0494° applied, and retains
+0.0167°. That is the intended trade — a single-pair measurement is more
noise than signal, and applying it whole would have been worse on average.

On the pair that first exposed the problem, 2011-03-10 15:03:46 against
15:14:17, the displacement falls from −0.1151° to −0.0015°, while the two
same-direction controls from the same day are unchanged to four decimal
places.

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
- **v1.2.0 angles carry the uncorrected backlash**, up to 0.120° per sweep
  and 0.24° between opposed sweeps on the worst day.
- **Seven v1.2.0 days are also missing their noise subtraction**, an
  unrelated processing fault: 2012-01-27, 2012-01-30, 2012-02-07,
  2012-02-09, 2012-04-02, 2012-08-14 and 2012-08-17. A rerun wrote the
  corrected file under an intermediate name, found the stale output
  already in place, and skipped the rename, so the stale file survived.
  The symptom is far more finite gates than neighbouring days — on
  2012-08-17, 287,712 against 98,919. These days are correct in v1.3.0,
  and the rename now overwrites unconditionally.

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
  above, is not corrected. Re-measured by correlation over 56 days it comes
  to b = +0.0054 ± 0.0015° with a scatter of 0.0100° against a control
  scatter of 0.0258°, i.e. below the floor of the method, so there is
  currently nothing to act on.
- **A static azimuth offset**, if any, is invisible to all of this. Opposed
  pairs measure only the direction-reversing half of a pointing error; a
  constant offset common to both directions cancels exactly and would need
  an absolute reference, such as a surveyed target or the sun.

## Reproducing the analysis

Four scripts in the repository, all runnable standalone:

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
- `backlash_survey.py` — the correlation measurement used for v1.3.0. Finds
  the direction-reversing offset per day on either axis, from the whole
  clutter field rather than from isolated peaks, and reports the
  same-direction control alongside every number.

Typical use:

```
python pointing_survey.py rhi --root <L1 tree> --days <day list> \
    --max-pairs 20 --out pairs.csv
python pointing_survey.py rhi --root <L1 tree> --days <day list> \
    --max-pairs 20 --same-direction --out control.csv
python pointing_fit.py pairs.csv --applied-offset -0.072
python pointing_fit.py control.csv --applied-offset -0.072
```

For the backlash measurement:

```
python backlash_survey.py ppi --root <L1 tree> --days <day list> \
    --max-gap-s 86400 --max-scans 100 --out backlash_ppi.csv
python backlash_survey.py rhi --root <L1 tree> --days <day list> \
    --max-gap-s 86400 --max-scans 100 --out backlash_rhi.csv
```

Two settings there are not arbitrary. `--max-gap-s 86400` lets a pair span
the whole day: clutter is static, and widening the gap from 2 h to 24 h
*improved* the same-direction control floor (0.0149° → 0.0109°) while
raising the median from 6 to 9 pairs per day, so the extra pairs cost
nothing. The scan cap samples evenly across the day rather than taking the
first N files — on 2012-07-11 the head of the day gives b = −0.043° from
its single pair and the whole day gives +0.004° from three.

Do **not** widen the rate tolerance to collect more pairs. It looks
harmless, since backlash does not depend on rate, but the same-direction
controls degrade from 0.008° to 0.047° when rates are mixed, which means
something rate-dependent is still in there.

Always run the same-direction control alongside. It is the thing that
distinguishes a real direction-reversing error from an artefact of the peak
estimator, and it costs nothing.
