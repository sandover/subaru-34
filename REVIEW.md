# Check the evidence

[Primary fit](astrometry/primary.psv) · [Original positions](astrometry/original.psv) · [Original 80-column records](astrometry/original.obs) · [Follow-up](FOLLOWUP.md)

For an independent orbit, load the primary file into [Find_Orb](https://www.projectpluto.com/fo.htm). The [ADES](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/ades-format/) pipe-separated rows give UTC, observatory code and decimal degrees. A common local label groups the proposed object. The original records preserve the individual report IDs. Each file stands alone. Combining overlapping files would double-count observations.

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

[Original table](data/positions.csv) · [Seven DECam positions](astrometry/additional.psv) · [Four held-out CFHT positions](astrometry/excluded.psv)

The primary file combines 14 Subaru and seven DECam positions. Several DECam positions summarize sequences at a reference time. Preserve the assigned weights from the CSV to reproduce the published fit. The excluded file keeps the original 568 approximation. The [MPC filing](cfht/README.md) used remeasured centers and T14.
