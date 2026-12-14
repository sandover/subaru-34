# Known asteroids in the 18 July CFHT images

I recovered (720422) 2001 HQ68 in all eight CFHT detectors used to search for Subaru 34 on 18 July 2012. On the four red exposures where I measured the candidate, the asteroid falls 0.048–0.089 arcseconds from its JPL Horizons position and 33.09–35.55 arcseconds from the candidate. The two points also move in different directions. Across the 48-minute span of the red images, HQ68 moved 1.68 arcseconds per hour east and 0.57 north. Horizons gives 1.68 east and 0.59 north over the same interval. The earlier joint fit to the candidate’s red exposures ([centers.json](../centers.json)) gave 1.32 west and 0.70 south. [Measurements](measurements.csv) · [Candidate motion](../centers.json) · [HQ68 ephemeris](../identity/horizons-720422.json)

| Known asteroid | Measured positions | Median offset | Offset range |
|---|---:|---:|---:|
| (720422) 2001 HQ68 | 8 | 0.078″ | 0.043–0.127″ |
| (13054) 1990 ST15 | 7 | 0.043″ | 0.014–0.171″ |
| (380574) 2004 RL114 | 2 | 0.039″ | 0.038–0.040″ |
| (787686) 2016 GP94 | 2 | 0.410″ | 0.349–0.471″ |

The first three asteroids land inside the region bounded by the reference stars used to fit each plate. In the red images, each HQ68 center falls 41–43 pixels from the nearest fitted star. Both 2016 GP94 measurements fall more than 1,800 pixels from the nearest fitted star. The plate correction extrapolates that far, and Horizons gives this asteroid a 0.188″ three-sigma positional major axis. The larger offsets show why this check applies locally. The controls test the plate and the recovery of a known mover. They leave the faint candidate’s identity and centroid uncertainty open.

## Repeat the measurement

1. Download the eight 18 July FITS detector products from [the CFHT exposure list](../identity/exposures.json). Save them under the listed filenames. CFHT program 12BF03 used MegaPrime to image the galaxy cluster RXCJ 2315-0222.
2. From the cfht directory, run the command below with Astropy, NumPy and SciPy installed. Use `--inspect` to include the exploratory SkyBoT positions as well. The local [Horizons responses for 1990 ST15](horizons-13054.json), [2004 RL114](horizons-380574.json) and [2016 GP94](horizons-787686.json) include the original query URLs. [Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) · [SkyBoT cone search](https://ssp.imcce.fr/webservices/skybot/api/conesearch/)

```sh
python cfht-controls/measure.py /path/to/fits
```

The script uses the original Pan-STARRS plate corrections and verifies each exposure midpoint directly from the FITS header. It predicts the detector position from Horizons’ astrometric right ascension and declination for station T14. It finds a local peak within 14 pixels, fits a circular Gaussian with free width and a sloping background to the native pixels, then inverts the corrected plate to recover sky coordinates. Positive residuals point east and north. The fitted amplitude signal-to-noise ratio is a local fit diagnostic. The code skips bright pixels above 42,000 counts, which omits the 11:51:26 exposure for 1990 ST15. Each control fit uses only the pixels around that asteroid.
