# Did other cameras cover the predicted path after 2021?

**No new night emerged from these records.** Three Blanco exposures looked close enough to check individual detectors. The predicted positions miss all 183 detector footprints. These misses cannot constrain the object’s brightness. The [Rubin observations](../rubin/README.md) remain a separate test.

## Which images reached the right patch of sky?

I screened the [NOIRLab DECam records](decam-index.json) and [ESO records](eso-index.json) from the saved 2022–2026 search boxes. These files include the queries and rows available at search time in December 2026. They cover selected instruments and exposure cuts, with incomplete coverage of 2026. The [2023 DECam retry](decam-retry-2023.json) overlaps the main index and adds no independent sample.

The offline check propagates the [21-position solution](../results/orbit.json) to each midpoint using the [same orbit code](../orbit.py), station 807 and [Paranal station 309](309.txt) from the [MPC list](https://minorplanetcenter.net/iau/lists/ObsCodes.html). It adds 120″ to each screening radius as a guard. This allowance is a choice for finding nearby fields, with no assigned confidence level.

| Camera | Exposures | Screening radius before guard | Closest center | Candidates |
|---|---:|---:|---:|---:|
| DECam | 240 | 1.21° | 1.065° | 3 |
| OmegaCAM | 51 | 0.72° | 1.321° | 0 |
| ERIS | 39 | 1.00° | 3.056° | 0 |

The earlier screen included [OmegaCAM](eso-positions.json) but skipped ERIS because it had no radius entry for that camera. The table includes all 39 ERIS records under a deliberately generous screen.

## Where did the forecasts land on the detectors?

| DECam exposure | UTC date | Nominal miss in pixels | Smallest miss among earlier sampled paths |
|---|---|---:|---:|
| 1430781 | 2025 Oct 30 | 1,393 | 1,297 |
| 1431578 | 2025 Nov 1 | 1,184 | 1,088 |
| 1431579 | 2025 Nov 1 | 1,182 | 1,086 |

The second comparison uses [three saved forecasts](decam-positions.json). One used Subaru, 2019 and 2021. Two used Subaru and the Chilean positions through 2018 or 2019. For each center I tested 72 points around the three-standard-deviation ellipse after adding 0.5″ to each semiaxis, plus the center. These samples do not exhaust the possible orbits. The miss measures the largest coordinate violation of a detector boundary, minimized across detectors and tested points.

Run `python coverage/check.py` from the repository root. It reads the saved [NOIRLab queries and margins](detectors.json) and three JSON responses named for the exposure MD5 values. It projects positions using the archived detector headers and checks the earlier margins. This replays the detector calculations from saved metadata. It does not regenerate the earlier orbit families, inspect pixels or query an archive.

## January 1, 2025 Subaru visits

Six [forecast centers](hsc-positions.json) miss their respective unpadded [CADC index queries](hsc-index.json) for HSCA34835800 and HSCA34836000. The same index returns both visits at their target GRB 081105. A padded query can include a rectangular corner outside the camera. These results suggest a field miss. Only detector information can settle coverage. No Subaru pixels entered this comparison.
