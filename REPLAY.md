# Subaru 34 · Review the measurements and repeat the fits

[Return to the evidence](README.md)

## Check the saved evidence

From the repository root, use Python 3.13. Installing the [requirements](requirements.txt) needs network access. The verification runs offline.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The four fits use saved positions. Expect maximum errors of 0.203″ for Subaru and 0.274″ for the earlier CFHT reduction. The [annual test](annual/README.md) evaluates the separate T14 centers. [Input hashes](SHA256SUMS)

## Orbit and uncertainty

I propose that four Subaru Hyper Suprime-Cam tracklets (short sequences of positions) reported through COIAS (H495293, H430117, H495294 and H489648; 14 positions in 2015–16) belong to one trans-Neptunian object. Searching where the Subaru-based orbit pointed, I found seven more positions in archival DECam images from 2017–21. The fit to these 21 positions on 11 nights gives the barycentric elements below, with the object 41.99 au from the Sun on 17 September 2018. A possible CFHT detection from 18 July 2012 lies outside the fit.

| a (au) | e | q (au) | i | Period | H_r |
|---:|---:|---:|---:|---:|---:|
| 58.69 | 0.475 | 30.84 | 4.46° | 449 yr | 7.71 |

The largest residual (angular error) among the 14 Subaru positions is 0.20″. The earlier CFHT centers (code 568) fall within 0.275″ of the prediction. The [filed T14 centers](annual/README.md) from the same images fall within 0.224″. [Orbit results](results/orbit.json) · [Elements in both frames](population/README.md)

Subaru took the original images, and COIAS contributors reported the moving sources. My contribution is the proposed linkage, the archival search and the orbit analysis. I used OpenAI Codex to help search the archives, write and run the analysis, and prepare this record. On [13 December](data/subaru.json) and [14 December 2026](validation/wamo_2026-12-14.txt) the Minor Planet Center (MPC) listed all 14 Subaru positions as isolated, with no designation. Another team may already have linked these tracklets.

**Why “Subaru 34”?** My [initial search](METHODS.md#start-with-the-public-observations) found 128 possible three-night links. Of those, 55 joined different report IDs, including 54 from Subaru. Four predicted the middle night within 0.75″ root mean square error. Entry 34 was one of those four. The number is my search label, with no official standing.

## Observations

| UTC date | Telescope | Positions | Role |
|---|---|---:|---|
| 18 Jul 2012 | CFHT/MegaCam | 4 | Held out. Four r-band detections move 1.19″ in 48 minutes against a forecast of 1.22″. I reported remeasured positions to the MPC under code T14 on 14 December 2026. [Details](cfht/README.md) |
| 18 Sep 2014 | Subaru/HSC | 0 | Not used. One exposure shows a 5.2σ peak 0.11″ from the forecast, but 2 of 110 control searches scored higher, which misses the threshold I set. [Details](hsc-2014/README.md) |
| 15, 22, 23 Jul 2015 | Subaru/HSC (COIAS) | 3, 5, 4 | Fitted |
| 7 Sep 2016 | Subaru/HSC (COIAS) | 2 | Fitted |
| 15 Nov 2017, 17 Sep 2018 | Blanco/DECam | 1 each | Fitted. Four-minute sequences cannot show motion on their own. [Figure](figures/blanco-2017-18.png) |
| 4 Sep 2019 | Blanco/DECam | 1 | Fitted. One joint position from six exposures. Only two single-exposure positions pass my screen. [Details](blanco-2019/README.md) |
| 11, 13 Sep 2021 | Blanco/DECam | 1 each | Fitted. A nearby star affects the second position. [Figure](figures/blanco-2021.png) |
| 26, 27 Nov 2021 | Blanco/DECam | 1 each | Fitted. Weak. The 26 November exposures slightly favor a stationary source. |

I submitted only the four CFHT measurements to the MPC. I have not submitted the seven DECam positions.

Two additional October green images cover earlier forecasts. Neither adds an observing night. [Detector checks and pixel replay](decam-october/README.md).

[All positions](data/positions.csv) · [Detector downloads](data/images.csv) · [Timeline and MPC filing](cfht/TIMELINE.md) · [Methods](METHODS.md)

## Selection and its limits

In a [repeat with one exposure per night](REVIEW.md), 193 of 5,000 randomized sets of sky patches predicted the Subaru positions at least as closely as the target. This comparison starts at the measured locations and omits the initial search.

The Subaru tracklets alone do not determine a bound orbit, so the DECam positions carry the distance and the orbit shape. I chose where to look in the DECam images using the Subaru-based prediction, and that choice gives every cross-telescope test a head start:

- An orbit fitted to the five Blanco nights from 2017 to September 2021 predicts all 14 Subaru positions within 0.68″. When I kept each DECam detection's distance from its search center and randomized its direction, 5% of trials (4,961 of 100,000) did as well. Adding November 2021 brings the largest miss to 0.61″. With only 2017–19 it reaches 38.8″.
- For 4 September 2019, a joint moving-source fit to three difference images scored well, but 6 of 26 nearby comparison patches scored at least as well. A later single-exposure test found that the six peaks trace the forecast more closely than any of 860 shifted comparison tracks. All six fall slightly south of the forecast.
- Splitting the data into two groups of six nights tests internal consistency. Group A holds the four Subaru nights, CFHT 2012 and Blanco 2019. Group B holds the other six Blanco nights. A predicts the six Blanco positions in B within 0.33″. B predicts the 14 Subaru positions within 0.62″ and the CFHT positions within 1.05″. Both groups inherit the original selection. [Details](robustness/README.md) · [Multi-year false-track tests](chain-test/README.md)

## Known-object checks

No catalog orbit matches. Every orbit in MPCORB (1.6 million entries), the 8,482 JPL trans-Neptunian orbits and the OSSOS catalog misses at least one position by more than 3,000″. Compared directly against 44,296 MPC positions of 2,008 known objects, mostly with short arcs, the closest record lies 518″ from the predicted path. The same catalog search missed 2 of 170 known short-arc objects, so a prior identification remains possible. A search of 8.8 million isolated MPC positions recovered the four Subaru tracklets and no fifth. [Catalog searches](validation/search2_catalogs_summary.md) · [Direct comparisons](validation/checks/expanded.md) · [Isolated-file search](validation/search1_itf_summary.md) · [Images before 2012](validation/archive/README.md)

## Decisive test

Five Rubin r-band visits from 19–24 July 2025 should show the object moving 86″. I recorded the [prediction and scoring procedure](https://github.com/sandover/subaru-34/tree/86b0428df644f001d33124b9d087ea9f0b583caf/rubin) on 14 December 2026 in commit 86b0428. As of that date, I had not inspected the Rubin pixels. Git cannot tell us who viewed the images or when. Four visits on 9 November 2025 serve as a separate check. I have tested the procedure on simulated images only. [Prediction and procedure](rubin/README.md)

## Consequences if the linkage holds

| Topic | Result |
|---|---|
| [Neptune encounter](dynamics/README.md) | The nominal orbit passes 1.86 au from Neptune, about 2.4 Hill radii, in early 2051. In the model, a then falls by 1.2 au over the next century (period 449 → 436 yr), as expected for a scattering object with q near 31 au. Without the DECam positions, the Subaru data cannot predict the pass. |
| [Resonance](dynamics/README.md) | None of 17 trial orbits stays locked in the 5:2, 8:3, 11:4, 19:7 or 30:11 resonance for 2 Myr. All change a by more than 1.5 au within 1.23 Myr. |
| [Catalog context](population/README.md) | 32 of 8,482 JPL trans-Neptunian orbits fall within broad limits on a, q and i. [Other close Neptune approaches](encounters/README.md) |
| [Size](size/README.md) | H_r = 7.71 gives D ≈ 110 km for an r-band geometric albedo p_r = 0.10, and 78–156 km for p_r = 0.20–0.05. |

## Repository layout

| Folder | Contents |
|---|---|
| [data](data), [results](results), [orbit.py](orbit.py) | Positions, image index, site codes and the orbit fits |
| [cfht](cfht/README.md) | 2012 CFHT detections, controls, MPC report and the [timeline](cfht/TIMELINE.md) |
| [blanco-2019](blanco-2019/README.md) | Single-exposure test of 4 September 2019 |
| [new-pixels](new-pixels/README.md) | 2012 CFHT motion in two disjoint image pairs |
| [hsc-2014](hsc-2014/README.md) | 2014 Subaru exposure and detector coverage |
| [chain-test](chain-test/README.md), [robustness](robustness/README.md) | False-track tests and the two-group split |
| [validation](validation/search2_catalogs_summary.md) | MPC and catalog searches, known-object trials, pre-2012 images |
| [rubin](rubin/README.md) | 2025 Rubin prediction and scoring procedure |
| [dynamics](dynamics/README.md), [encounters](encounters/README.md), [population](population/README.md) | Neptune encounter, resonance tests and catalog comparison |
| [size](size/README.md) | Photometry and diameter estimate |

## Reproduce the fits

After setup, run the following from the repository root.

```sh
python orbit.py > check.json
```

For each of the four runs, compare `max_subaru_arcsec` and `max_cfht_arcsec` with [the reference output](results/orbit.json), allowing for small numerical differences. The script starts from sky positions and does not repeat the image measurements. The [population](population/README.md) and [dynamics](dynamics/README.md) analyses also need `pip install -r requirements-analysis.txt` and the [JPL DE440s kernel](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp). The dynamics chart needs `rsvg-convert`. Scripts that refresh archive data call `curl`. Each folder lists its own inputs and commands.

## Rebuild the figure

The [figure script](guide/plot.py) reads [annual prediction errors](annual/results.json). It uses the rows with zero common nightly error. [Compare the second error model](annual/README.md).

```sh
python -I guide/plot.py /tmp/review.png
```
