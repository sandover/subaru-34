# Search 3 — False-positive test of the Subaru linkage (Stage A)

Date: 14 December 2026
Code: `fp_prep.py`, `fp_fit.py`, `fp_screen.py`, `fp_mc.py`
Raw results: `fp_mc_pilot.jsonl` (100 trials, seed 777),
`fp_mc_results.jsonl` (500 trials, seed 20261214)

## Question

This pilot asks a limited question about the Subaru measurements.
how often do four unrelated COIAS tracklets, standing in the same
time-and-sky relation to each other as the real four, admit a single
bound orbit near 42 au that fits all their positions as well as the
real linkage fits its own?

## What the existing control covers

The randomization already in the repo (METHODS.md) covers a different
stage. It kept each Blanco dot's distance from its search center,
randomized the dot's direction, refit the five Blanco nights, and
counted how often the resulting orbit's largest Subaru miss matched or
beat 0.681 arcsec: 4,961 of 100,000 trials (4.96%). It tests the Blanco
backward prediction, given dots at the observed radii. It does not
test the original four-tracklet Subaru linkage at all, and METHODS.md
already states it "cannot give a probability that the object exists."
This search tests the Subaru stage. Stage B (the archival legs) is
discussed at the end.

## Design

Pool. All COIAS isolated tracklets in the Isolated Tracklet File as
downloaded for Search 1: observations with site code T09 and an H
designation, grouped by designation and night. 225,282 tracklets,
871,444 observations, epochs March 2014 to December 2019, median 4
observations per tracklet. This is the pool the original search drew
from.

Configuration. The real four tracklets stand in a fixed relation:
nights at +0, +6.97, +7.98 and +419.78 days from the first, at sky
offsets (east, north) of (0, 0), (−208″, −75″), (−242″, −87″) and
(+1854″, +504″) from the first tracklet's mean position. A
configuration-matched quadruple is an anchor tracklet plus one
tracklet inside each slot window: within ±2 days of the slot epoch and
within 0.30° of the slot position. Counted over the whole pool, 2,099
anchors have at least one candidate in every slot, and the pool
contains 60,241,174 such quadruples (median 19,458 per eligible
anchor). Trials sample quadruples uniformly: anchors are drawn with
probability proportional to their quadruple count, then one candidate
per slot uniformly, all four tracklets distinct, slots 2 and 3 on
different nights. The real quadruple is excluded if drawn.

Fitting pipeline (the same for random trials and, first, for the real
linkage as a calibration):

1. Two-body screen (`fp_screen.py`). The line-of-sight velocity is the
   poorly determined quantity — a free six-parameter fit of the real
   Subaru tracklets slides to an unbound orbit (e = 1.58) that fits at
   0.191″, so the bound family is only reachable the way the original
   search reached it, by scanning the geometry (METHODS.md: trial
   distances 24–200 au). The screen scans the topocentric line-of-sight
   velocity over 8 values centered where the heliocentric velocity is
   perpendicular to the sightline, spanning ±0.0035 au/day (the full
   bound heliocentric radial range at these distances). At each value
   it fits the attributable and the distance by weighted
   Levenberg–Marquardt (σ = 0.20″, the repo's Subaru weight) with a
   Kepler propagator. Observer geometry is orbit.py's own.
2. N-body check (`fp_fit.py`). If the screen's best bound fit with
   distance in 35–50 au has its largest residual at or below 2.0″, the
   trial is promoted: the three best grid values are refit with
   orbit.py's own n-body integrator, weights and optimizer settings,
   line-of-sight velocity held at the grid value.

Success: a promoted n-body fit that converges, is bound (orbital
energy < 0), lands at 35–50 au, and has its largest residual over all
positions at or below 0.203″ — the published first_21 fit's largest
Subaru residual (`results/orbit.json`).

Calibration. Run on the real four tracklets (assembled from the pool),
the pipeline succeeds: the screen's best bound in-band fit is 0.196″,
and the first n-body refit gives a bound orbit at 43.14 au with
largest residual 0.197″. The test recognizes the real linkage.

## Results

600 random quadruples were fitted (76 minutes of wall time).

- **Successes: 0.** No random quadruple admitted a bound orbit in
  35–50 au fitting within 0.203″.
- **Promotions: 0.** No random quadruple passed the screen at 2.0″
  either, so the n-body stage was never reached by a null trial.
- 161 of 600 trials (27%) admitted a bound two-body fit at some
  distance; only 21 (3.5%) had a bound fit landing in 35–50 au. Those
  21 fits' largest residuals run from 171″ to 958″ (median 606″).
  Every one of them is at least 840 times the real linkage's 0.197″.
- The closest bound fit at any distance missed by 80.7″, at 10.7 au.
  Widening the distance band to 30–60 au changes nothing: the closest
  in-band miss stays 171″.

## What this does and does not establish

The direct rate is an upper bound, and on its own it is weak: 0
successes in 600 trials bounds the per-quadruple false-link rate
below 0.50% at 95% confidence, and 60,241,174 pool quadruples times
that bound is 300,000 — no use by itself. Anyone quoting only that
product would be hiding the rest of the measurement.

The rest of the measurement is where the trials actually fail.
A chance linkage has to clear three hurdles in sequence, and the
measured rates are: a bound fit in the 35–50 au band exists at all in
3.5% of random quadruples; such a fit reaches even 171″ in 1 of 600
(0.17%); it reaches the 2.0″ promotion line in 0 of 600. The observed
in-band bound fits cluster at 171–958″ — arcminutes, not fractions of
an arcsecond — with no tail reaching toward 0.203″. For a chance
linkage to match the real one, the residual would have to fall
another factor of 840 below the best of 600 tries. The data give no
sign that the tail does that; the honest statement is that the
false-link probability per quadruple is far below the 0.50% the
direct count can certify, and that pinning its exact value would take
either vastly more trials or a tail model this search does not
pretend to have.

Assumptions and selection effects, stated plainly:

- The 60,241,174 count reconstructs the search space with windows
  matched to the configuration that was actually found (±2 days,
  0.30°). The original search scanned wider ranges (gaps of 2–45 days,
  trial distances 24–200 au), so its full combination space was
  larger in some dimensions and different in shape. The count is the
  space of quadruples that resemble the realized one, not a census of
  everything the original scan touched.
- The fitter is a search, not an existence proof. A bound solution
  the grid and the optimizer both miss would make chance look rarer
  than it is. The guard against this is the calibration: the same
  pipeline finds the real linkage's bound solution, and the failure
  margin for random sets is a factor of ~840, not a whisker.
- Trials use all observations of each drawn tracklet (median 4 per
  tracklet, ~16 positions per quadruple, against the real 14).
- The two-body screen can in principle misjudge a borderline case;
  that is why it only promotes, and success is judged solely by
  orbit.py's n-body fit. The promotion line (2.0″) sits ten times
  above the success envelope and was never approached by a null
  trial (best in-band bound fit: 171″).

## Stage B — the archival legs (not run)

Extending this test to the Blanco and CFHT legs takes more than
refitting. The Blanco dots were found by searching images at
positions the Subaru orbit predicted, so a false-positive rate for
that leg has to rerun the detection step itself: take the DECam
images (or their detection catalogs) for the relevant nights, place
search centers from randomized data — random directions at the same
radii, as in the existing control, or centers from random Stage A
orbits — run the same subtraction and dot-finding, and refit. The
images and the detection pipeline are not in this repo, so that test
was not run here. Two cautions follow. First, the legs are not
independent draws: the Blanco search was guided by the Subaru orbit,
so multiplying a Stage A rate by the existing 4.96% Blanco control
would not give a valid joint probability. Second, the CFHT leg is a
single forecast made before the images were checked; there is no
distribution to sample from one realized event. A chance rate for it
would come from counting dots of comparable brightness in those
MegaCam detectors and asking how often four of them land within
0.05–0.24″ of a predicted position — measurable from the images,
not from catalogs.

The decisive test of the whole linkage remains the one named in
Searches 1 and 2: a new night, with the prediction placed on record
first.
