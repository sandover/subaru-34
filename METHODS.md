# Methods

## Start with the public observations

I searched the MPC’s [isolated observations](https://docs.minorplanetcenter.net/mpc-ops-docs/identifications/) for groups with compatible motion. The search tested trial distances of 24–200 astronomical units (au) and gaps of 2–45 days. The December 11 search found 128 possible three-night links. Of these, 55 joined different report IDs, including 54 from Subaru. Fifteen of the 55 fit bound orbits with a root mean square error below 1″. Four predicted the middle night within 0.75″ by the same measure. Entry 34 was one of those four, linking July 15, 22 and 23 of 2015. A longer search added the September 2016 pair. I then used trial orbits to select archive images and search positions. This selection matters for every test below.

The [catalog replay](validation/replay/README.md) repeats the search through the fourth Subaru night. It compares the strongest return in each scrambled catalog with the observed fit. The [random four-group check](validation/search3_false_positive_summary.md) asks a narrower question and documents corrections to the original pilot.

[COIAS](https://web-coias.u-aizu.ac.jp/details/procedure) assigns the H identifiers. To check current status, query the MPC’s [Where Are My Observations API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/wamo/) with the following request body.

```json
["H495293 T09", "H430117 T09", "H495294 T09", "H489648 T09"]
```

[The snapshot](data/subaru.json) preserves the original 80-column records, status and designation fields from 13 December 2026. The numeric suffix in [positions.csv](data/positions.csv) numbers the records in time order. I converted fractional UTC days to modified Julian dates (MJD) and hours of right ascension to degrees. I kept extra digits for repeatability. They carry no claim of extra precision.

## Check the archival images

[The image index](data/images.csv) maps each position to its original detector data. The figures show processed excerpts. NOIRLab’s [Astro Data Archive](https://astroarchive.noirlab.edu/) supplies Blanco/DECam images. The [Canadian Astronomy Data Centre](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/) supplies CFHT/MegaCam images and the Solar System Object Image Search ([Gwyn, Hill & Kavelaars 2012](https://ui.adsabs.harvard.edu/abs/2012PASP..124..579G/abstract)). The original teams retain credit for the observations.

### Blanco in Chile

- **D1–D2, 2017–18.** I aligned the images to Gaia DR3 stars and fit a common position offset across three filters per night. Each frame had its own brightness and sloping background. The four-minute sequences cannot establish motion. A stationary fit moved each center by less than 0.02″.
- **D3, 2019.** I matched the sharpness of three image pairs, subtracted each repeat and fit a common moving point to all three differences. The best motion ran 3.11″ west and 1.12″ south per hour. Six of 26 nearby comparison patches scored at least as well when I let the speed and direction vary.
- **D4–D5, September 2021.** I matched the star profiles and subtracted the other night’s image at each location. A point remained on each night. A nearby star affects the second position.
- **D6–D7, November 2021.** These matches carry less weight as evidence. The three exposures on 26 November 2021 slightly favor a stationary point. Compare the five-night and seven-night fits to see their influence.

To test how much the initial search helped, I kept each detection’s distance from the search center and randomized its direction. In 4,961 of 100,000 approximate five-night trials, the largest Subaru miss matched or beat 0.681″. This test assumes a detection at every radius and omits the wider orbit search. It cannot give a probability that the object exists. This package reports the control counts from the search. The orbit script repeats only the fits.

### CFHT in Hawaii

I saved [the initial prediction](data/cfht-forecast.csv) before checking the images. It used all four Subaru nights and seven Blanco nights. I initially read the archive times as exposure starts. After inspecting the images, I checked the headers. Start time plus half the 320-second exposure matched the archive time within a second. Removing the extra 160 seconds shifted the forecast by about 0.07″. The table gives both versions in degrees.

I aligned each detector to Pan-STARRS DR2 stars and fit a point plus a sloping background in the same 2.6″ square on each red exposure. The four centers C1–C4 miss the corrected forecast by 0.07″, 0.05″, 0.14″ and 0.24″. To check motion, subtract C1 from C4, multiply the right ascension difference by the cosine of declination and convert both components to arcseconds.

In a separate test with a deeper background image, six of 48 artificial stationary points gained at least as much from a free motion fit as the candidate did. The green images from 16 July 2012 offer no secure second night.

## Repeat the orbit fits

[orbit.py](orbit.py) reads the positions in file order. Each run uses the first 3, 5, 7 or 21 rows. The last run includes Subaru. All runs exclude CFHT. The script uses the first three Chilean directions to estimate an initial straight path. It then adjusts six coordinates to minimize weighted errors east and north on the sky.

- The site codes in [sites.txt](data/sites.txt) give MPC longitude and parallax constants for Cerro Tololo (807), Subaru (T09) and the Maunakea approximation for CFHT (568).
- Astropy supplies Earth and planet positions from its built-in model. The numerical integration includes solar gravity, the eight planets, the Moon, the Sun’s acceleration and light travel time. The code uses [JPL mass parameters](https://ssd.jpl.nasa.gov/astro_par.html).
- The fit assumes independent errors per coordinate of 0.20″ for Subaru, 0.25″ for D1–D3 and 0.35″ for D4–D7. These working weights do not capture shared errors within a night or the chance of picking the wrong detection.
- [Results](results/orbit.json) give heliocentric position in au and velocity in au/day along equatorial ICRS axes at the stated MJD on the TDB time scale. Offsets give prediction minus observation in arcseconds, east then north. The 21-row fit puts the object 41.99 au from the Sun in September 2018. Its largest CFHT miss is 0.274″. This refit uses different weights and a fresh 2019 motion fit, so it differs slightly from the archive search forecast.

## Test plans

Several folders hold a plan.md that I wrote before running the test it describes. I committed each plan together with its results, so git cannot confirm their order. Commit 86b0428 records the Rubin prediction and scoring rule. The project records document only tests on simulated images.

## Further tests and correction, 14 December 2026

The [isolated-file search](validation/search1_itf_summary.md) covers 8,875,325 positions within the date and coordinate limits of the calculation. The [catalog comparison](validation/search2_catalogs_summary.md) found no nominal match. Earlier wording overstated what that excludes. [Known-object trials](validation/checks/README.md) show why a catalog miss can occur even for an identified body.

The initial two-body calculation also suggested an asteroid passed 14 arcseconds from the 2019 position. [JPL Horizons](validation/checks/anchor.json) puts it about 4,350 arcseconds away. This correction changes the interpretation of that apparent conjunction. It leaves the candidate positions and fitted orbit unchanged.

[Earlier images](validation/archive/README.md) yielded no secure additional night. The [Rubin plan](rubin/README.md) separates the July search from a November check. Both July groups contribute to choosing the peak, so they do not supply two independent confirmations.

Related pages: [2019 single-exposure positions](blanco-2019/README.md) · [Multi-year false-track tests](chain-test/README.md) · [2014 camera coverage](hsc-2014/README.md)
