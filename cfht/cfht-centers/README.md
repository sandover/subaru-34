# Which July 18 images give us usable positions?

**Four red frames and one green frame give us positions worth testing in an orbit fit.** The red peaks move 1.085″ west and 0.483″ south in 47 minutes 53 seconds. The last green peak extends the sequence to 62 minutes 40 seconds and the displacement to 1.60″. We knew where to search from earlier work. These measurements reuse the same night and leave the identification provisional.

The CFHT QSO Team took the images for Florence Durret’s program 12BF03. [The original image panels](../../figures/cfht.png) show the red sequence. Our [test plan](plan.md) sets the screen for individual exposures. The [full results](results.json) include every peak, FITS midpoint, calibration check and rejection reason.

## July 18, 2012 at CFHT

| Exposure | UTC midpoint | Peak S/N | Plants recovered | Nearby peaks as high | RA, Dec (degrees) | East, north error (″) |
|---|---|---:|---:|---:|---|---|
| G 1549790p03 | 10:45:35.612 | 2.67 | 242/573 | 100 | Reject | — |
| G 1549791p04 | 10:51:43.567 | 3.36 | 328/591 | 63 | Reject | — |
| G 1549792p05 | 10:57:51.744 | 1.99 | 384/753 | 237 | Reject | — |
| G 1549796p02 | 11:24:16.624 | 4.67 | 645/744 | 62 | 349.07369640, −1.84820502 | 0.122, 0.107 |
| R 1549798p03 | 11:39:03.390 | 4.68 | 490/553 | 33 | 349.07359418, −1.84825661 | 0.110, 0.099 |
| R 1549799p04 | 11:45:11.463 | 6.42 | 556/590 | 24 | 349.07355230, −1.84826928 | 0.087, 0.091 |
| R 1549800p05 | 11:51:26.226 | 6.58 | 690/721 | 20 | 349.07351279, −1.84829740 | 0.067, 0.070 |
| R 1549806p02 | 12:26:56.683 | 7.21 | 697/726 | 23 | 349.07329259, −1.84839081 | 0.064, 0.059 |

All three rejected green peaks fall below four times the local scatter. The search also recovered fewer than two-thirds of artificial sources in each of those images. Allowing a curved sky background moved the first green peak by 1.42″. It moved each passing peak by less than 0.021″.

## How to interpret the errors

We searched the same 2.6″ square of sky in each exposure of a given color. The earlier forecast guided the choice of two box centers. We gave the fit no speed, sequence or individual prediction. We refit each detector’s coordinates against Pan-STARRS DR2, starting from the earlier star registration and keeping the same quarter of the reference catalog out of the fit. We built each stellar profile by aligning and combining stars from the fit. We tried that profile on a 0.05″ grid with a sloping sky background on the original 25 × 25 pixels and refined the peak with local parabolas.

For peak S/N we divided the best profile score by the scatter of scores at the centers of nearby boxes (1.4826 times the median absolute deviation). Searching the whole box gives noise and other objects more chances to win. The nearby peak column counts equally strong or stronger maxima before we added plants, using the same denominator as the recovery column. We excluded patches with extreme pixels above ten times the local scatter in absolute value. Real stars and galaxies remain. These counts describe the field and give no discovery probability.

We added a copy of the measured profile to each comparison patch at a random offset within ±0.8″ per axis. We used the [earlier brightness estimates](../README.md) of red 24.47 and green 25.22. The plants reuse the observed background noise and omit extra photon noise from the source. We counted a recovery within 0.4″. For each axis we took the 68th percentile of absolute errors among recoveries and combined it in quadrature with the same statistic for the withheld stars. The errors assume we chose the right peak. They omit common catalog offsets and differences between the planted profile and the real source. Test the four red positions separately before adding the single green point.

## Repeat

Use the July 18 URLs and filenames in [forecast.json](../forecast.json). The script checks the detector hashes against downloads.json and reads plates.json and ps1.csv from the same directory. Run from this folder with NumPy, SciPy and Astropy.

```sh
python -B measure.py /path/to/CFHT-FITS
```
