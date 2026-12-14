# July 18 motion in two separate pairs of CFHT images

**Both pairs show the change expected from the same moving red point, but one nearby sky track scores as high as the candidate.** The test narrowly misses the threshold we set in advance. It gives another reason to take the July 18, 2012 sighting seriously and leaves it provisional.

A moving point leaves two marks when we subtract its earlier image from its later image. The earlier location goes dark and the later location goes bright. We fixed both locations from the saved orbit that leaves July 2012 out. We subtracted the four public CFHT red images in disjoint pairs, without using the DECam reference or the July 16 images. The two pairs agree on the amount of light even though the point travels over three times farther in the second pair. [Test plan](plan.md) · [Saved image forecasts](forecast.json)

| Earlier → later exposure | Forecast displacement | Fitted flux in magnitude-25 units | Score in local scatter units | Controls scoring as high or higher |
|---|---:|---:|---:|---:|
| 1549798 → 1549800 | 0.31″ | 1.4033 | +1.65 | 11 of 176 |
| 1549799 → 1549806 | 1.06″ | 1.4040 | +3.91 | 1 of 176 |

We ranked each trial on its weaker pair. One of 176 shifted tracks met or exceeded the candidate by that rule. At the earlier estimate of red magnitude 24.47, moving sources planted in the original pixel grids scored positive in both pairs 170 of 176 times and met or exceeded the candidate 102 times. Stationary plants of the same constant brightness did so 42 times and once, respectively. We held the stellar calibration and masks fixed. A constant stationary point should largely cancel. Unequal seeing, registration errors and sources that change brightness can still leave residuals. The controls reuse the same sky images, so the ranks describe this field and carry no discovery probability. The shorter pair moves less than the width of a stellar image, which helps explain its weaker score. [Exposure midpoints, file hashes and all control values](results.json) · [Earlier red brightness estimate](../size/README.md)

The CFHT QSO Team took these exposures for Florence Durret’s program 12BF03. The raw test inputs are the archive’s calibrated detector images. This calculation reuses the photons from the existing July 18 sighting. An additional night would test the linkage.

## Repeat

Download the four detector images using the exact `archive_url` values and corresponding filenames in [results.json](results.json). Run the script with Python, NumPy, SciPy and Astropy. It checks each detector’s SHA-256 against the original download record and uses the saved sky coordinates, stellar registration and photometric scale. The `candidate_flux25` values are the amplitudes of the predicted positive and negative pattern when fit simultaneously with a local sky plane.

```sh
python -B new-pixels/measure.py /path/to/CFHT-FITS > repeat.json
```
