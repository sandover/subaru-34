# Multi-year false-track tests

The evidence survives a search of nearby sky in four years. It depends on how much room I give the orbit prediction, especially in 2012. This experiment reuses 24 photographs. I still need another observing night.

## A test with one orbit

I took an [earlier orbit](anchor.json) from the 14 Subaru positions and four tentative 2021 positions. None of the four years below entered that fit. I asked where that single orbit puts the object, then ran the same search at nearby places in the same photographs. A lower count means fewer other patches of sky looked as convincing.

| Year | Comparison patches matching or beating the target at the exact forecast | Allowing up to 1.2″ per coordinate for everyone |
|---|---:|---:|
| 2012 | 538 of 719 | 7 of 719 |
| 2017 | 2 of 449 | 17 of 449 |
| 2018 | 17 of 1,472 | 93 of 1,472 |
| 2019 | 0 of 855 | 5 of 855 |

I mixed patches from different years to create 10,000 false trails. I ranked each trail by its weakest year. **At the exact forecast, 3,109 matched or beat the candidate. With the small search box, none did.** The 2012 signal peaks 0.6″ east of this forecast. Giving every patch room to move lets me pick it up. Only 25 offsets had complete coverage in every year. Six matched at the exact forecast and zero matched with room to move. [Single-orbit results](one-path.json)

These draws reuse hundreds of sky patches. They cannot tell me the odds of a discovery. I already knew the candidate, telescope fields and good nights. I kept the initial Subaru search and the choice of the 2021 signals fixed. An unrelated object or selection effect at those steps could survive this test.

## Offsets from the single orbit

The [four red CFHT peaks](../cfht/cfht-centers/README.md) average 0.57″ east and 0.09″ north of the single orbit. The longer I extrapolate, the more the prediction spreads along a preferred direction. The 2012 offset lies inside the expected spread. The [six 2019 peaks](../blanco-2019/README.md) average 0.15″ west and 0.34″ south. All six fall south, so the offset deserves attention.

The [uncertainty calculation](uncertainty.json) propagates small position errors through the original equal-weight fit. I assume 0.20″ per Subaru coordinate, 0.35″ per 2021 coordinate and a shared 0.15″ error each night. Relative to the orbit uncertainty alone, the mean offsets reach 0.66 and 2.18 times the one-standard-deviation ellipse radii in their respective directions. Adding the measurement errors of the peaks and a 0.15″ shared error on the test night changes these to 0.50 and 1.35. The errors assume correct source matches. Four 2019 peaks failed individual quality checks. I use them here to diagnose the direction of the discrepancy, without adding them to the orbit.

## Choices given to the comparison fields

The [initial replay](results.json) follows the [plan](plan.md). It lets both the target and comparison patches choose among three archived forecasts in 2012 and 2019, two in 2017 and 2018, and the best night of five in 2017 and three in 2018. Later forecasts draw on earlier follow-up results. The best 2019 offset reaches the edge of the box for one forecast. I therefore added the single-orbit test above. Both replays favor 15 November in 2017 and 17 September in 2018 when I allow small offsets.

- I filter each image using its star width and remove a broader background. I scale the result by the typical scatter in nearby sky. For 2012 and 2019 I compare light at the predicted start and end in each frame and keep the weaker of the two groups of exposures. For 2017 and 2018 I cap each filter score at ±4 before summing and divide by the square root of the exposure count.
- I apply the same fine offset to all images in one night. I choose a separate offset each year. This gives both real and false trails more freedom than a physical orbit. Each year's rank counts scores at least as high, including the test point, divided by the number of patches including the test point. I sample comparison scores with replacement. The exact resampling fraction assumes independent yearly draws.
- I add a simulated point at the primary forecast on each selected night, at three and six times the local scatter per image. I add its approximate Gaussian response after filtering. In the initial replay, the stronger plant wins within 0.6″ in 677/704, 428/449, 1,280/1,478 and 826/855 patches respectively. These idealized tests ignore additional photon noise, source color and shape errors.

## Alternative September 2021 pairs

I took [nine pairs](september.json) from the earlier search that passed the orbit test, including seven from deliberately displaced searches and one bright stationary contaminant. I reversed each displacement and fitted each pair to the same 14 Subaru positions, leaving November 2021 out. The [alternate orbits](impostors.json) all fit the original Subaru data to within 0.18″ root mean square. I then checked the original positions in the public table.

The preferred September pair (step 2374) came closest in 2018 and 2019, missing by 0.88″ and 1.14″. Its largest 2012 miss reached 4.18″. A decoy (2348) came closer in both 2012 and 2017, but missed 2019 by 4.94″. **The 2019 images help distinguish paths that look equally plausible in the early data.** The earlier search helped choose these positions. This comparison reuses the selected peaks and tells me how well the dates fit together.

## Repeat the test

Use the base [Python dependencies](../requirements.txt). Download each detector file in [inputs.json](inputs.json) from its url and save it under its file name. I include the archived forecasts and CFHT corrections. The code checks SHA-256 hashes before scoring. CFHT program 12BF03 and the Blanco/DECam teams supplied the images through CADC and NOIRLab. The orbit starts at the epoch in anchor.json in heliocentric astronomical units and days. From the chain-test directory run the commands below. They rewrite the result tables.

```sh
python replay.py /path/to/images
python one_path.py .. /path/to/images
python uncertainty.py .. ../cfht/cfht-centers/results.json
python impostors.py ..
```
