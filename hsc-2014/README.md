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

## Correction · We recovered the detector files on December 14

We previously inferred that the missing chip could record the object 21 minutes earlier. **That inference was wrong.** We assumed that the [instrument log's channel numbers](https://subarutelescope.org/Instruments/HSC/hsc_ccd_anomaly.html) mapped directly onto the processed image from left to right. The [preview of 6428](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr2_dud/00991/HSC-Y/thumbs/flattened-0006428-009.png) shows stars on the left and a blank right half. The forecast falls on the right, near column 1597 of 2048. The image quality flags settle the question for this file.

PDR3 omits chip 9 from all 22 visits. The earlier PDR2 archive retains individual full-resolution images in the parent corr directory even when the sky tile lacks a calibrated copy. [Our earlier reconstruction](missing.csv) correctly suggested where the chip lay. We now use each file's own sky coordinates and mask. The files contain processed detector data. The raw electronics readout could answer a different question about the original failure.

| UTC date | Visit and PDR2 download | What the quality flags show near the main forecast |
|---|---|---|
| Sep 18 | [6428](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr2_dud/00991/HSC-Y/corr/CORR-0006428-009.fits) | All 441 pixels carry BAD, INTRP and NO_DATA. Software filled in the values. |
| Sep 18 | [6444](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr2_dud/00991/HSC-Y/corr/CORR-0006444-009.fits) | All 441 carry NO_DATA. 399 also carry BAD and INTRP. |
| Sep 22 | [7186](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr2_dud/00995/HSC-R/corr/CORR-0007186-009.fits) | All 441 carry NO_DATA. None carry BAD or INTRP. |
| Sep 22 | [7254](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr2_dud/00995/HSC-I/corr/CORR-0007254-009.fits) | All 441 carry NO_DATA. None carry BAD or INTRP. |

The table uses 21 × 21 pixel boxes. We repeated the check for both forecasts and expanded each box to 61 and 129 pixels per side. [Every box](chip9.csv) carries NO_DATA throughout. We count no brightness measurement or evidence of absence. For September 22, require a documented explanation of the flags and independent calibration before testing any apparent light.

Download the four files with an HSC account. From this folder run `python3 chip9.py /path/to/downloads` and compare the output with [chip9.csv](chip9.csv). [SHA-256 hashes](chip9.sha256) identify our copies. To check the frame ID use `SELECT frame_id FROM pdr2_dud.frame WHERE visit=6428 AND ccd=9` on PDR2. The result is HSCA00642947.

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
