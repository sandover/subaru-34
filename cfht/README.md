# CFHT/MegaCam, 18 July 2012

Four red exposures show a faint point moving southwest. The original analysis already measured 1.19″ of motion. On 14 December 2026 I estimated a position and uncertainty in each exposure and tested how easily a stationary point could fool me. Every test here uses the same night.

| Question | Evidence |
|---|---|
| Which exposures give usable positions? | [Individual measurements](cfht-centers/README.md) and [selection rule](cfht-centers/plan.md). Four red and one green passed. I reported only the complete red sequence. |
| Did I place the images correctly? | [Known asteroid controls](cfht-controls/README.md) and [Gaia star check](cfht-report/plate-check.json). |
| Could a variable star mimic motion? | [Eight-image comparison](cfht-motion/README.md). The last red exposure matters. Without it the red sequence alone favors a stationary source. |
| What went to the MPC? | [Four filed positions](../astrometry/filed-2012.psv) · [Reporting decision](cfht-report/README.md). Filter [these results](cfht-centers/results.json) to band R with an empty reject list. The uncertainties assume I picked the right source. |

The [original table](../data/positions.csv) retains C1–C4 and the historical Maunakea code 568 for reproducibility. The filing uses new centers for the same exposures and the CFHT-specific code T14. I asked the MPC to check attribution. Neither set enters the main orbit. The [earlier fit](centers.json) and the [remeasured fit](cfht-report/plate-check.json) use different estimates of the centers.

Related pages: [Observation timeline](TIMELINE.md) · [Archive search and methods](METHOD.md) · [Offline calibration notebook](Calibration.ipynb) · [Images with forecast circles](../figures/cfht.png) · [Main README](../README.md)

## Repeat the tests

From this directory use the [main Python dependencies](../requirements.txt). Download the eight individual CFHT detector images using the file and url fields in [the exposure list](identity/exposures.json). Save this [Legacy Surveys DR10 reference image](https://www.legacysurvey.org/viewer/fits-cutout?ra=349.0734780479&dec=-1.8482720388&pixscale=0.262&size=400&layer=ls-dr10&bands=grz) as ls-dr10.fits in the same image directory. The motion test uses this image to subtract the fixed sky. The scripts check file hashes. Regenerating the centers and star comparison replaces their local JSON tables.

```sh
images=/absolute/path/to/images
python cfht-centers/measure.py "$images"
python cfht-controls/measure.py "$images" > repeat-controls.csv
python cfht-motion/measure.py "$images" "$images/ls-dr10.fits" > repeat-motion.json
cd cfht-report
python verify.py "$images" ../plates.json
python duplicate.py
```

Compare the two repeat files with [the control measurements](cfht-controls/measurements.csv) and [motion results](cfht-motion/results.json). The duplicate check reads a saved response. Its dummy label identifies the test query only.

The CFHT QSO Team took the images for Florence Durret’s program 12BF03. CADC provides the detector files. I used Pan-STARRS stars for calibration, Gaia DR3 for comparison, SkyBoT and JPL Horizons for asteroid controls, and the DESI Legacy Imaging Surveys for background subtraction.
