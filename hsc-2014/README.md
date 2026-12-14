# September 18, 2014 · One point of light, no motion test

**Subaru recorded light less than one pixel from our prediction. Two of 110 nearby searches found stronger peaks.** The result misses our [advance test](test-plan.md). We keep it outside the orbit. One exposure cannot tell us whether the point moved.

## What the photographs show

The Hyper Suprime-Cam Subaru Strategic Program took a 270-second near-infrared exposure of the DEEP2-3 field on September 18. Visit 6436, detector 15, contains the expected location. We subtracted the median sky from nine later exposures with some usable area, requiring at least three references at each pixel. We then searched two circles of radius 1.3 arcseconds, one for each [forecast](predictions.csv). The two forecasts differ in whether they use the proposed 2021 sightings.

| Test | Result |
|---|---|
| Peak near the forecast including 2021 | 5.23 times the local noise, 0.112″ from the forecast |
| Peak near the forecast omitting 2021 | 0.81 times the noise |
| Same search at nearby locations | 108 of 110 scored lower. Our rule required at least 109. |
| Artificial stars in the comparison patches | We recovered 59 of 110 at magnitude 23 and none at 24 or 25. Larger numbers mean fainter stars. |

The [measurement](measurement.json) uses 319 of 349 search pixels after quality cuts. Real sky features can leave strong residuals, so the noise score alone overstates the case. The control rank cannot tell us the probability that this point belongs to Subaru 34.

**Two follow-up checks use the same light.** We summed a three-pixel radius around the selected peak before subtraction and estimated the sky six to ten pixels away. The [2014 aperture](persistence.csv) scores 5.75 times the scatter of nearby apertures. All six usable later images from 2015–2019 score between −0.20 and 0.90. A steady source of similar brightness looks less likely. Noise, an image defect or an unrelated temporary source could still explain the light.

The original forecast assumed 09:58:23 UTC. The image header records the midpoint in atomic time. Converting it to UTC gives 09:55:40.389, about 163 seconds earlier. At that time the 21-position orbit predicts pixel (266.915, 267.220), just 0.040″ from the winning pixel (267, 267) on a grid of 0.168″ pixels. This measures the distance to a pixel center. It gives no precision estimate for the object's position. We kept the original score and decision.

## Why the other pictures matter

The [Canadian archive index](camera.json) suggested 19 possible exposures. Subaru's [detector corners](detectors.csv) put only one prediction inside a listed chip across 22 visits. The revised Deep image request returned 62 cutouts across several years. Five match the 2014 list. Visits 6428, 6444, 7194 and 7262 have no finite variance anywhere in their cutouts. No October visit appears. The catalog rules out the planned September 22 six-image test in this release.

**The missing detector could hold a second exposure.** Subaru lists 103 science chips per visit and omits number 9 throughout. Four [estimates of its location](missing.csv) place both forecasts on that chip for visits 6426, 6428, 6444, 7184, 7186, 7252 and 7254. None places October's target on it. These estimates use neighboring detector corners and camera symmetry. They cannot establish image quality.

[Subaru's instrument log](https://subarutelescope.org/Instruments/HSC/hsc_ccd_anomaly.html) records saturation in channels 1 and 2 by September 2014. It lists problems in channels 3 and 4 starting in 2017. Prioritize raw visit 6428, roughly 21 minutes before 6436. Check the channel and calibration first. Visit 6444 lies close to the boundary between halves. Only another exposure can test the roughly one arcsecond of predicted motion on either side of 6436. [NAOJ announced a temporary suspension of the SMOKA raw archive](https://www.adc.nao.ac.jp/) on December 1, 2026.

### Which part of detector 9?

The [camera model](https://github.com/lsst/obs_subaru/blob/main/hsc/camera/camera.py#L242-L283) gives chips 8, 9 and 15 nearly identical orientations. The [amplifier map](https://github.com/lsst/obs_subaru/blob/main/hsc/camera/1_47.fits) and [raw header example](https://subarutelescope.org/Instruments/HSC/hsc_header_v1.txt) put channels 1 and 2 at low detector x. The catalog corners on adjacent chips put low x toward the south. This suggests that the southern half suffered saturation.

Across four estimates and two forecasts, 6428 lands 77–79% of the way from south to north, in channel 4. Look for [detector 009, identifier 1_47](https://subarutelescope.org/Instruments/HSC/ccd.html) in visit 6428 (expected raw frame HSCA00642947). For 6444 the estimate spans 49.6–51.9%. Visits 7186 and 7254 land around 37–40%, likely on saturated channel 2. Verify the actual orientation and masks in the raw files before interpreting brightness.

## Reproduce the checks

Use the [HSC public archive](https://hsc-release.mtk.nao.ac.jp/doc/index.php/data-access__pdr3/) with a registered account. In CAS Search run [frames.sql](frames.sql) on PDR3 Citus and save the gzip CSV as frames.csv.gz. In Image cutout upload [cutouts.txt](cutouts.txt), select warp, PDR3 u/deep (revised), 45asec for each half-size, image, mask and variance. Leave Permit no-data area off. Save the tar as images.tar. The archive supplies single exposures on a common sky grid. Credit the [HSC collaboration and Subaru Telescope](https://hsc-release.mtk.nao.ac.jp/doc/index.php/acknowledging-hsc__pdr3/).

Run from this folder with NumPy, SciPy and Astropy. The last command also needs the public orbit repository root as its second argument and its analysis dependencies.

```sh
python3 detectors.py frames.csv.gz
python3 missing.py frames.csv.gz
python3 measure.py images.tar
python3 persistence.py images.tar
python3 midpoint.py images.tar ..
```

Positive margins indicate positions inside a detector. Negative values measure a violation of a straight edge, not necessarily distance to the nearest corner. The [original index check](coverage.py) and [edge tests](boundary.py) use the saved CADC responses. Run each without arguments to review the earlier selection.
