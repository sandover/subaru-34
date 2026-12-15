# Two October DECam images along the Subaru 34 forecast

Two public 90-second green exposures cover the saved trajectory on 8 October 2015 and 5 October 2016. Both give fewer than 3.3 times the local scatter anywhere within 1.32″ of either forecast. Neither supplies a position for the orbit.

| UTC midpoint | DECam exposure and detector | Score at joint forecast | Strongest nearby | Controls at least as strong | Estimated 5σ depth |
|---|---|---:|---:|---:|---:|
| 2015-10-08 02:45:37.287 | [482763, S1](https://astroarchive.noirlab.edu/api/retrieve/6aaeac22b26e146ee41d6e97f96fceaa/?hdus=24) | 0.32 | 2.42 | 38/320 | Zero point unavailable |
| 2016-10-05 03:37:53.236 | [580879, S14](https://astroarchive.noirlab.edu/api/retrieve/dfaa76484ef4267c4797d5a307879654/?hdus=12) | 2.69 | 2.99 | 26/320 | g ≈ 23.78 |

FITS headers give the exposure ID, start time and duration. The detector sky maps put both forecasts at least 124 pixels from the nearest edge in each image. The measured widths of stellar images are about 1.43″ and 1.33″ respectively. Both exposures came from the Dark Energy Survey program 2012B-0001 on the Blanco telescope. The earlier 2016 images [580877 in i](https://astroarchive.noirlab.edu/api/retrieve/159f1a7a4469a401e1b285fb8ca5c7dd/?hdus=12) and [580878 in r](https://astroarchive.noirlab.edu/api/retrieve/55220d6987631e3a513f6c3415724c90/?hdus=12) sample the same field within four minutes. Across that interval the expected shift is less than 0.2″, much smaller than the width of a star. Stationary light and noise remain plausible explanations for the peaks.

## Repeat the image check

Download the two detectors linked above with the filenames listed in [exposures.json](exposures.json). Install the [repository requirements](../requirements.txt) and run from the root.

```sh
python decam-october/measure.py DIRECTORY_WITH_DETECTORS > october-results.json
```

The script verifies the FITS hashes, times and detector IDs and repeats the measurements in [results.json](results.json). It samples a Gaussian-filtered image after subtracting a broader Gaussian background. Scores use the robust scatter at 320 nearby placements. The peak search spans five pixels around each prediction and repeats the same search at each control position. Adjacent trials can share noise. The counts describe these images, and the score units describe local scatter.

The two saved forecasts come from the earlier DECam search. One joint orbit used the Subaru tracklets and provisional Blanco positions through 2021. The other stopped before 2021. The saved coordinates are fixed inputs to this image check. The final 21-position orbit uses its own [fit](../results/orbit.json). The green depth for 2016 uses the header zero point and the local scatter for a Gaussian point source. It does not measure completeness under crowding. The 2015 header supplies no compatible zero point, and neither test excludes a fainter source.

Image credit goes to the Dark Energy Survey, the Blanco and DECam teams, and the NSF NOIRLab Astro Data Archive.
