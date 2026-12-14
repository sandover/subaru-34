# A five-night test of Subaru 34

The July exposures provide the main test, and the November exposures a second one. Five Rubin red exposures span 19–24 July 2025 UTC. The predicted object moves 86 arcseconds across the stars. [Visit times and logged depths](visits.json) · [Brightness estimates](anchors.json)

The [Rubin reports at the Minor Planet Center](https://b612.ai/rubin-mpc-downloads/) contain 985 measurements at the five July times. Only 0–21 reach the expected brightness, depending on which earlier measurement I use. [The report search](catalog.json) found no match. A search of the images could reach fainter sources. I have not inspected the Rubin pixels.

## Prediction uncertainty

I refit the orbit three ways. The entries give separation from the 21-position prediction and uncertainty along the longest axis (one standard deviation), in arcseconds. The three fits share Subaru measurements. The search for the 2019 signal used information from 2021. Agreement tests sensitivity to removing data. Only the new images can test the prediction independently.

| Input | July separation | July uncertainty | November separation | November uncertainty |
|---|---:|---:|---:|---:|
| Subaru and Blanco through 2021 (21 positions) | 0 | 1.53 | 0 | 1.44 |
| Subaru and Blanco through 2019 | 0.56 | 10.61–10.65 | 0.59 | 10.16 |
| Subaru and CFHT only | 48.80–48.85 | 97.62–97.73 | 42.83 | 85.76 |

The Hawaii-only fit allows a wide range of paths. Its center falls roughly 49 arcseconds away in July, well inside its own uncertainty along the long axis. Each fit allows 0.15 arcseconds of shared error per UTC day. The uncertainty assumes correct links. [Nine predictions](predictions.json)

## Decide before opening the pictures

1. Run [July.ipynb](July.ipynb) in the Rubin Science Platform. Check for one detector per visit and calibrated pixels. Rubin describes [the registry query](https://dp2.lsst.io/v/SP-3082/tutorials/notebook/205/notebook-205-2.html) and [visit images](https://dp2.lsst.io/products/images/visit_image.html). I ran only the synthetic cells locally. The live adapter assumes the exposure interface and needs verification against the available release.
2. Stack the first two images separately from the last three. Search the first July prediction's three-standard-deviation ellipse using a common sky offset across all five visits. Use a fixed 0.8 arcsecond Gaussian width at half maximum and 0.2 arcsecond pixels. At the joint peak require a filter score of 6 overall and 3 in each group. Scores use nominal noise units. Interpolation, stars and bad pixels can inflate them.
3. Repeat on 24 displaced tracks spaced 16 arcseconds apart. A masked target or fewer than 19 usable controls means inconclusive. Inspect only if the target beats all usable controls and meets the score cut. Otherwise stop. No tuning the path or opening November to rescue a miss. The two groups share the peak selection. The best possible rank among 24 controls and one target has a resolution of 1 in 25. Treat July as a screening test and November as the independent check.
4. Before claiming a recovery, check stationary sources, individual images and the measured star shapes. Independently hide fake tracks in the real field and measure how often the method finds them. A blank has little weight unless the test reliably finds sources at my expected brightness. A July survivor earns a separate November test.

## Rehearsal

The scorer received shuffled synthetic images without labels or input offsets. It found 249 of 250 tracks within 0.4 arcseconds at the estimated red magnitude 23.89 and 146 of 250 half a magnitude fainter. Zero of 250 blank trials passed. These trials assume Gaussian noise and exactly matching star shapes. They say nothing about the actual false alarm rate among stars or galaxies. [Trial counts](trial.json)

From this directory run `python predict.py` with the base dependencies. Then run `python build.py` to embed the predictions and regenerate the notebook and trial counts with NumPy and SciPy.
