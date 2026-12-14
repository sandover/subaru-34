# The 18 July CFHT light favors motion over a stationary variable

The four green and four red exposures favor the predicted southwest track over one fixed point, even when its brightness can change independently in every frame. The result survives removal of any exposure. Within each filter, the last exposure supplies most of the evidence for motion. Keep the 18 July 2012 association provisional.

I reused the eight archived detector images and the [deep DECam reference subtraction](../README.md). I measured the light left over at the saved positions from the orbit that excludes July 2012. I compared that light with the best fit for a fixed point that could brighten or fade relative to the reference in each exposure. The exposures run from 10:45 to 12:27 UTC, with the four green frames first. The forecast shifts 2.57″ over that span.

The free-motion fit to all eight subtracted frames gives **−1.40″/h east and −0.72″/h north**. The forecast gives approximately −1.44″/h east and −0.50″/h north. Every fit that leaves out one frame still moves southwest. The fixed forecast scores 112.08 in squared local-scatter units. The best fixed point scores 62.34 and fits the red frames while taking very little light from the green ones.

| Frames and comparison | Forecast minus best stationary score |
| --- | ---: |
| All eight, one fixed point | +49.74 |
| All eight, independent fixed point in each filter | +17.31 |
| Leave out any one frame, one fixed point | +31.11 to +46.93 |
| Leave out both final frames, one fixed point | +21.04 |
| All four red frames | +14.75 |
| First three red frames, without 1549806 | −3.47 |
| All four green frames | +2.56 |
| First three green frames, without 1549796 | −2.33 |

Dropping 1549806 weakens the eight-frame result most. The six early frames still favor motion over one fixed point because the green and red groups favor different positions. When each filter gets its own stationary position, the advantage comes largely from the final image in each group. The two best fixed positions differ by about 1.62″. That comparison allows for two variables with very different colors, each visible in only one filter. A blend in which both contribute in the same filter would need a separate test.

At 176 nearby positions, I repeated the fits on the residual maps and planted points at red magnitude 24.47 and green magnitude 25.22. Zero of 176 shifted tracks matched the all-frame gain, and zero matched after planting stationary points of constant brightness, stationary points varying by a factor of three, or stationary points that switched from brightening to fading. Zero of 176 matched the +17.31 gain against independently fitted stationary positions by filter after I planted two points at the observed separation, one visible in each filter. Fifty of 176 moving plants met or exceeded the +49.74 gain and 80 of 176 met or exceeded +17.31 against the two-position model. The trials share the same images, and the candidate was already known. The ranks describe this field and provide no discovery probability. An additional night would test the association.

## Repeat

Use the FITS filenames, archive URLs and hashes in [results.json](results.json), together with the [Legacy Surveys reference cutout](https://www.legacysurvey.org/viewer/fits-cutout?ra=349.0734780479&dec=-1.8482720388&pixscale=0.262&size=400&layer=ls-dr10&bands=grz). The script checks each file hash. It aligns the CFHT pixels and subtracts the reference using the [original audit](../audit/deep_reference.py). The CFHT QSO Team took the exposures for Florence Durret’s program 12BF03. Run with Python, NumPy, SciPy and Astropy.

```sh
python -B cfht-motion/measure.py /path/to/CFHT-FITS /path/to/ls-dr10.fits > repeat.json
```

For each frame, the code divides the output of a point-source filter by its scatter on nearby sky. It sums the squared values across frames, fitting an independent flux in every frame. The moving fits use positive light. The main stationary fit permits either sign and searches a 4.8″ square on a 0.06″ grid. These scores use local scatter and correlated image pixels. The score differences have no formal chi-squared significance. The script also reports a fit after shifting the forecast by up to 0.36″ per axis and a separate linear motion fit. The plants use the response of the same point-source filter to a Gaussian profile. They test the residual maps and leave the alignment and subtraction fixed.
