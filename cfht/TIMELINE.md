# Subaru 34 · Evidence through 15 December 2026

The main orbit uses 21 positions from 11 nights in 2015–2021. A possible detection on 18 July 2012 would extend the arc to nine years. The evidence still allows a mistaken match or a prior discovery.

**15 December 2026 · Interpretation.** The [annual check](../annual/README.md) predicts the four filed positions within 0.224″. The [exposure-order comparison](../conditional/README.md) reuses the 2019 images. Neither adds a night or changes the fit. The four 2012 positions remained queued on December 15.

**14 December 2026 · MPC report.** I submitted four new measurements of the 18 July 2012 images to the Minor Planet Center (MPC). The MPC listed all four in its processing queue at my last check. I submitted that one night only. The MPC has not yet ruled on the measurements, and no official identification links the years.

**14 December 2026 · Remeasurement.** The [September 2019 peaks](../blanco-2019/README.md) follow the expected motion more closely than all 860 nearby comparison tracks. Only two positions passed the single-exposure screen, 13 minutes apart, so I did not submit them and kept one joint position for that night. A [four-year comparison](../chain-test/README.md) shows that the 2012 result depends on allowing room around the prediction. I added no observing night.

## Nights and their roles

| UTC date | Observation | Role in the main orbit |
|---|---|---|
| 18 Jul 2012 | Canada–France–Hawaii Telescope (CFHT). Four r-band images show about 1.19″ of motion southwest in 48 minutes. The orbit predicts 1.22″. | Held out. The last red image carries much of the evidence for motion. |
| 18 Sep 2014 | [Subaru](../hsc-2014/README.md). One image shows light within a pixel of the prediction. Two of 110 control searches scored higher. | Not used. The result missed my threshold and gives no motion. |
| 27–28 Oct 2014 | [Blanco](../october-2014/README.md). Weak light at two forecast locations. | Outside the fit. No independent measurement of motion. |
| 15, 22, 23 Jul 2015 and 7 Sep 2016 | Subaru. COIAS contributors reported four tracklets. I propose that they belong together. | 14 positions on four nights. The MPC listed all 14 as isolated on 14 December 2026. |
| 15 Nov 2017, 17 Sep 2018 and 4 Sep 2019 | Blanco/DECam. Possible detections at the predicted locations. The short visits in 2017 and 2018 cannot establish motion on their own. | Three positions on three nights. |
| 11, 13 Sep and 26, 27 Nov 2021 | Blanco/DECam. September helps predict the Subaru positions. A nearby star complicates one measurement. November gives weaker evidence. | Four positions on four nights. |

I used the Subaru tracklets to choose where to search in Chile, so agreement across telescopes carries less weight than a detection on a fresh night. The four original CFHT positions and the four remeasurements describe the same light. Count that night once, even in an experimental orbit that includes it.

## Fresh tests

- **Subaru, September 2014.** I recovered four [detector 9 images](../hsc-2014/README.md) from an earlier release. Subaru flags both predicted locations in all four as NO_DATA, so they cannot test motion. The 1 October 2014 forecast falls outside the listed PDR3 chips.
- **Rubin, July 2025.** Five r-band visits could show 86″ of motion over five days. Score the two early and three late visits separately and keep November for a second test. Brandon Harvey recorded the forecast and scoring rule in commit 86b0428 on 14 December 2026. The project records document only tests on simulated images.

A source that stays put while the forecast moves suggests a background object. A blank image counts against the orbit only if the detector covers the prediction and recovers artificial sources at the expected brightness.

## Evidence files

[Position table](../data/positions.csv) · [CFHT remeasurements](cfht-centers/results.json) · [2014 exposure predictions](subaru-2014.csv) · [Rubin test](../rubin/README.md)
