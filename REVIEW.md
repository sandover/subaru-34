# Check the evidence

[Primary fit](astrometry/primary.psv) · [Original positions](astrometry/original.psv) · [Original 80-column records](astrometry/original.obs) · [Follow-up](FOLLOWUP.md)

For an independent orbit calculation, read the primary table as pipe-separated text. Run `python check_tables.py` to compare times, station codes and angles with the fit inputs and original 80-column records. The [ADES](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/ades-format/) pipe-separated rows give UTC, observatory code and decimal degrees. A common local label groups the proposed object. The original records preserve the individual report IDs. Each file stands alone. Combining overlapping files would double-count observations.

**Independent format check.** I parsed each file in `astrometry/*.psv` with Project Pluto’s [adestest](https://github.com/Bill-Gray/lunar/tree/110ab53d46e3e5f1952318360e7bb01cb4884674). From that source tree, run `make adestest`, then pass one PSV file to the executable. Observation counts, labels and stations matched. Times agreed within one millisecond and coordinates within 0.000000011 degrees after conversion. This checks the reader. An independent orbit solution would also test the dynamics and weighting.

These are analysis exports. They omit submission metadata and uncertainty weights. UNK leaves the reference catalog unspecified in this simplified export. Extra digits preserve the input coordinates through conversion. They do not measure precision. Different weights, observatory models and gravitational forces can change the fit.

## What the images show

The first panel shows CFHT/MegaCam exposure 1549798 from program 12BF03. Blanco/DECam supplied 696285, 774742, 893587, 1032436 and 1032840 in order. Each panel spans 8″. These single exposures illustrate where to look. The original [measurements](METHODS.md) use multiple images and different reductions.

[Field script](field.py) reads the [detectors](data/images.csv) by [filename and SHA-256](data/detectors.json). Run `python field.py DIRECTORY` with those files in a scratch checkout. It applies the saved CFHT reference-star correction and uses the DECam header coordinates. It samples a 0.1″ grid, smooths with a Gaussian of width σ = 0.25″, subtracts the field median and divides by 1.4826 times the median absolute deviation. The display clips at −2 and +5. The [full maps](data/fields.npz) retain the unclipped values. A bright spot can come from a star.

## How much does centering the search help?

Run `python controls.py` offline. I took the brightest point within 1″ of each of the five measured positions D1–D5. I approximated a new orbit fit using the local derivatives of the five-night model. Its largest miss across the 14 Subaru measurements was **1.437″**. The original analysis used more images and a full nonlinear fit, giving **0.681″**.

For each night I sampled from 311 comparison patches more than 5″ from the center. I drew five patches independently, repeated the peak search and fit approximation, then added a Gaussian source at each patch center and repeated the test. Each artificial source has width σ = 0.4″ and peak height five times the field scatter.

| Trial | Largest miss ≤ target | Also peak ≥ 3 on every night |
|---|---:|---:|
| Local sky | 193 / 5,000 | 0 / 5,000 |
| Same sky plus artificial sources | 1,538 / 5,000 | 1,465 / 5,000 |

All target peaks exceed three. I chose this diagnostic after seeing the data. The test reuses patches, starts at already selected locations and adds sources after smoothing. It misses many artificial sources. It cannot estimate a survey-wide false discovery rate or replace the [earlier controls](METHODS.md).

## Which positions matter?

[Original table](data/positions.csv) · [Seven DECam positions](astrometry/additional.psv) · [Earlier CFHT comparison, site approximation 568](astrometry/excluded.psv) · [Filed CFHT remeasurements, T14](astrometry/filed-2012.psv)

The primary file combines 14 Subaru and seven DECam positions. Several DECam positions summarize sequences at a reference time. Preserve the assigned weights from the CSV to reproduce the published fit. The excluded file keeps the original 568 approximation. The [MPC filing](cfht/README.md) used remeasured centers and T14.

**Count the 2012 exposures once.** The T14 file reproduces the astrometry and photometry sent to the MPC. It contains the four R rows with empty rejection lists in the [measurement results](cfht/cfht-centers/results.json), rounded for filing. Match by UTC. The earlier file uses different centers on those same images. Neither file enters the 21-position orbit.

For the reference fit, join [positions.csv](data/positions.csv) by UTC and station. Divide each east and north residual by its row's `sigma_arcsec` before squaring. Subaru uses 0.20″ per axis, D1–D3 use 0.25″ and D4–D7 use 0.35″. Station 807 represents Cerro Tololo in this calculation. The measurements from combined exposures are analysis inputs only.

For the 2012 image in the opening figure, DATE-OBS gives only the calendar day. Use MJD-OBS for the start or combine DATE-OBS with UTC-OBS, then add half the exposure duration. A date-only interpretation can trigger a FITS time warning. The plotted C1 midpoint is 11:39:03.390 UTC.
