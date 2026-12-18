# Subaru 34 · A proposed trans-Neptunian orbit from four Subaru tracklets

**Brandon Harvey · First published 13 December 2026 · Evidence through 15 December 2026 · Proposed linkage, awaiting independent review**

**One orbit fits 21 positions on 11 nights from 2015 to 2021.** The proposed link joins four Subaru reports to seven positions measured in Chile. The Subaru positions guided the search in Chile. That makes the agreement easier to obtain by chance.

The four 2012 positions from the Canada–France–Hawaii Telescope (CFHT) provide a separate test. They are the only measurements I filed. The linkage remains unconfirmed.

[Download fit positions](astrometry/primary.psv) · [Check the evidence](REVIEW.md) · [Plan a follow-up](FOLLOWUP.md)

| Data | In the reference orbit? | Reporting status |
|---|---|---|
| [14 Subaru positions](astrometry/original.psv) | Yes | COIAS contributors reported them |
| [7 DECam positions](astrometry/additional.psv) | Yes | I have not submitted these measurements |
| [4 CFHT positions from 2012](astrometry/filed-2012.psv) | No | I filed the remeasurements under T14. [How these differ from the original test](REVIEW.md#which-positions-matter) |

![Six fields from 2012 to 2021 with predicted positions and measured centers](figures/guide.png)

*Each panel shows a different patch of sky around the measured position. Cyan rings mark the orbit prediction and gold ticks mark the measured center. The bright neighbor near D5 complicates that measurement. The fit uses all five Chilean nights shown here. Only C1 tests an earlier year.* [Without markers](figures/fields.png) · [Exposures and processing](REVIEW.md)

## Could the wrong pair fit?

The three July 2015 nights could belong together while the September 2016 pair belongs to another object. In [512 scrambled searches](validation/replay/README.md), two produced a four-night link. Neither matched this fit. [Tests that retain the real starting nights](conditional/README.md) show why reusing the proposed 2016 pair matters.

## Testing other years

![Largest annual miss, including 0.223 arcseconds for the separate 2012 test and 0.566 arcseconds for 2021.](guide/result.png)

[Figure data and code](REPLAY.md#rebuild-the-figure)

The reference orbit predicts the [filed 2012 centers](annual/README.md) within 0.224″. An earlier reduction of the same images gave a maximum miss of 0.274″. These are two measurements of the same light. The [coverage search](coverage/README.md) added no night.

## Independent verification

Run `python verify.py` after [installing the requirements](REPLAY.md#check-the-saved-evidence).

Expect 21 fitted positions. The verifier uses the earlier CFHT reduction when it checks the 0.274″ maximum.

## Orbit and uncertainty

The nominal orbit puts the object 41.99 astronomical units from the Sun on September 17, 2018. The short Subaru sequences alone cannot establish a bound orbit. The [orbit and selection tests](REPLAY.md#orbit-and-uncertainty) explain which later positions carry the result.

## Observations

Start with the [observing log](REPLAY.md#observations) and [position table](data/positions.csv). Four 2012 measurements and the [2014 image test](hsc-2014/README.md) stay outside the fit.

## Selection and its limits

A stationary source could explain the November 26, 2021 signal. A nearby star complicates the September 13, 2021 measurement. The [selection tests](REPLAY.md#selection-and-its-limits) quantify how often nearby patches also fit.

## Known-object checks

The [catalog comparisons](REPLAY.md#known-object-checks) found no matching orbit. The search also missed two of 170 known short-arc objects, leaving prior identity open.

## Decisive test

The [Rubin test recorded on December 14, 2026](https://github.com/sandover/subaru-34/tree/86b0428df644f001d33124b9d087ea9f0b583caf/rubin) predicts 86″ of motion across five July 2025 visits. The [procedure](rubin/README.md) has been tested on simulated images only.

## Consequences if the linkage holds

[Explore the conditional results](REPLAY.md#consequences-if-the-linkage-holds) for the Neptune encounter, resonance, size and population.

## Repository layout

[Browse the investigation by folder](REPLAY.md#repository-layout) · [Filing timeline](cfht/TIMELINE.md) · [Measurement methods](METHODS.md)

## Reproduce the fits

[Repeat the four orbit fits](REPLAY.md#reproduce-the-fits) from the published positions. The image tests have separate inputs.

## Citation

Harvey, Brandon (2026). *Subaru 34 · A proposed trans-Neptunian orbit from four Subaru tracklets*. https://github.com/sandover/subaru-34

## Credit and reuse

Subaru took the original images, and COIAS contributors reported the moving sources. My contribution is the proposed linkage, the archival search and the orbit analysis. I used OpenAI Codex to help search the archives, write and run the analysis, and prepare this record. On [13 December](data/subaru.json) and [14 December 2026](validation/wamo_2026-12-14.txt) the Minor Planet Center (MPC) listed all 14 Subaru positions as isolated, with no designation. Another team may already have linked these tracklets.

Please [cite Brandon Harvey](CITATION.cff) for the proposed four-tracklet linkage, DECam measurements and orbit analysis. Credit the original observers, reporting teams and data providers separately.

© 2026 Brandon Harvey. I license my code under [MIT](LICENSE) and my original text, figures and tables under [CC BY 4.0](LICENSE-CC-BY-4.0.txt). When sharing that content, credit me, link to [this repository](https://github.com/sandover/subaru-34) and the [license](https://creativecommons.org/licenses/by/4.0/), and indicate any changes. Third-party images, catalog records and other source materials retain their own terms.
