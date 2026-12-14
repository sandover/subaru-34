# One hour in Chile · 4 September 2019

**The six images support a moving source. Only two pass our individual position checks, 13 minutes apart.** Hold the MPC report. Keep the single joint position D3 in the main orbit. This remeasurement adds no new night.

The Blanco telescope took six 360-second pictures through a narrow red filter. If Subaru 34 passed through this field, the orbit predicts that it traveled about three arcseconds in an hour. One arcsecond spans 1/3,600 of a degree.

We searched the **same 4.4″ square of sky** in every image. We took the strongest star-shaped peak each time, without telling the program which way to move or where to look within the square. Then we compared those peaks with the earlier prediction. The six peaks trace a path toward the southwest. A straight line through them gives 2.88″ west and 0.83″ south per hour. The orbit predicts 2.69″ west and 1.15″ south per hour. These rates use all six peaks, including the weakest ones.

![Measured positions against the six forecast positions](motion.svg)

## Which individual positions can we trust?

| Exposure | UTC midpoint to nearest second | Peak / local noise | Artificial points recovered | Miss from forecast | Screen |
|---|---|---:|---:|---:|---|
| 893584 | 06:51:25 | 2.94 | 41% | 0.62″ | Weak, low recovery |
| 893587 | 07:10:49 | 5.62 | 71% | 0.48″ | Pass |
| 893588 | 07:17:24 | 2.84 | 89% | 0.33″ | Weak |
| 893589 | 07:23:53 | 4.93 | 90% | 0.22″ | Pass |
| 893592 | 07:43:18 | 3.26 | 79% | 0.31″ | Weak |
| 893593 | 07:49:47 | 3.94 | 52% | 0.42″ | Weak, low recovery |

The [test plan](plan.md) calls for three passing peaks spanning at least half an hour. This is our screening rule. A passing peak must lie inside the window, reach four times the scatter at a fixed location and come from an image that recovers at least two thirds of artificial points within 0.4″. The two strongest peaks alone move west and slightly north. Their short span leaves the north–south component uncertain. [Full measurements](results.json)

**Known-world check.** Three of four exposures of 2013 RG158 pass and place it within 0.19″ of its interpolated JPL prediction. A competing peak on the search boundary wins in the fourth exposure, 893590. That failure illustrates why a strong peak alone cannot establish identity. The known object gives roughly twice the light of the candidate.

## How often do six unrelated peaks line up this well?

The six peaks miss the forecast by **0.417″** on average using root mean square distance, which gives extra weight to large misses. We moved the whole search to 860 other sky locations and repeated it through the same six exposures. The closest competitor missed by 1.017″. Of the 40 tracks at the same north–south position, which sample similar detector edges, the closest missed by 1.346″. [Comparison table](comparisons.csv)

We chose this comparison after seeing the peaks. The orbit guided our original choice of images and search area. These local counts cannot estimate the chance of a mistaken discovery across the full search. All six peaks lie south of their predictions. The [orbit uncertainty check](../chain-test/README.md) compares this offset with the expected errors. Another deep night would test identity more directly.

## Does one exposure drive the motion?

We dropped each image in turn and fit a straight line through the five remaining peaks with equal weights. **All six fits move southwest.** They give 2.77–2.99″ west and 0.71–1.05″ south per hour. Each fit predicts the missing peak within 0.31″. The forecast calls for slightly faster motion south than any of these fits. [Rates and misses](sensitivity.json)

We also tried all 720 ways to assign the six peaks to the six times. The real order came closest to the forecast, narrowly beating the next order (0.417″ versus 0.436″). It also won among eight orders that only swap peaks within the three repeated telescope pointings. The images differ in noise and each pair shares a patch of detector and sky. Those differences make the peaks unequal substitutes for one another. These rankings check the time sequence and give no discovery probability. Neither test changes the individual reporting decision.

## How to repeat the measurement

Use NumPy, SciPy and Astropy. Download the ten detector files from the url fields in [inputs.json](inputs.json) and keep the listed filenames together in a directory. From this folder run the commands below. They rewrite results.json, comparisons.csv and sensitivity.json.

```sh
python measure.py /path/to/detectors
python compare.py /path/to/detectors
python sensitivity.py
python chart.py
```

The scripts verify file hashes. We correct each detector against [Gaia DR3 stars](gaia.csv) with proper motions ([query](gaia-query.json)), reserve one quarter for checks, and fit the local star profile and a sloping sky background on the original pixels. Median withheld star errors range from 0.010″ to 0.016″ for the candidate frames. The timing uses the shutter start plus half the exposure. Fractional milliseconds can differ from the archive midpoint.

The single-frame test uses up to 836 nearby detector patches per image before screening. We insert scaled copies of the star profile into local sky using the prior joint fit for the brightness. Artificial points omit additional source noise. Position errors combine the 68th percentile absolute error on recovered points with the held-out star errors in quadrature. These errors assume a correct match. The second test moves the entire sky window in 10″ steps to ±200″, then keeps locations with finite patches on all six chips. We round each window translation to detector pixels and correct the peak for that rounding. The clean subset excludes patches with a pixel over ten local scatter units from the median. None of 571 clean comparisons matched the target.

The [inputs](inputs.json) include earlier predictions from the 2015, 2016 and tentative 2021 positions, JPL Horizons positions for 2013 RG158 and prior brightness measurements from repeat-image differences. The known-object comparison interpolates the ephemeris to the four control times. We credit PI Guaita and the Blanco/DECam team for program 2019B-1007, NOIRLab for its Astro Data Archive, ESA Gaia and JPL Horizons.
