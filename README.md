# Subaru 34 · A candidate world beyond Neptune

**Brandon Harvey · First published 13 December 2026 · Updated 14 December 2026 · Proposed orbit, awaiting independent review**

I propose that four groups of Subaru observations trace **one object about 42 times as far from the Sun as Earth**. I also identify possible sightings in images from two other telescopes. If all the matches hold, the observations span July 2012 to November 2021.

Subaru took the original images. COIAS contributors reported the moving points. My contribution is the proposed link between those reports, the orbit analysis and the search for additional sightings. I used OpenAI Codex to help search the archives, write and run the analysis, and prepare this record.

| Subaru night (UTC) | Original report | Positions |
|---|---|---:|
| 15 July 2015 | H495293 | 3 |
| 22 July 2015 | H430117 | 5 |
| 23 July 2015 | H495294 | 4 |
| 7 September 2016 | H489648 | 2 |

On 13 December 2026 the Minor Planet Center (MPC) listed [all 14 measurements](data/subaru.json) as isolated and returned no designation. Another team may already know this object or have proposed the same link. **Subaru 34** refers to entry 34 in my search. It has no official standing. This release documents my analysis. Formal discovery credit remains open. The brightness lets us estimate a range of sizes. We lack direct measurements of diameter and shape, and the evidence cannot establish dwarf planet status.

## A possible encounter with Neptune

**If the sightings belong together, Subaru 34 will pass about 279 million km from Neptune in early 2051.** Even across that gap, Neptune’s gravity could shorten the time the object takes to orbit the Sun by about 14 Earth years. The four Subaru nights alone leave too much uncertainty to predict the encounter.

![Neptune’s gravitational effect on the proposed orbit over a century](dynamics/neptune.png)

| Question | What the evidence suggests |
|---|---|
| [Will Neptune keep it in a repeating rhythm?](dynamics/README.md) | In a ten-million-year simulation, all 17 trial orbits changed size substantially. None showed a consistent long-term lock in the patterns we tested. |
| [How unusual is this orbit?](population/README.md) | Of 8,482 comparable JPL catalog orbits, 32 fell within our broad limits for size, shape and tilt. The count depends on those limits and where surveys looked. |
| [How large might it be?](size/README.md) | The brightness suggests a diameter of 110 km if the red geometric albedo is 0.10. A darker surface could imply 156 km and a brighter one 78 km. |

Two calculations agree on the predicted pass. Both depend on the proposed link. A sighting on a new night, at a position we predict before inspecting the image, would test that link.

## A prediction we can check

![Four CFHT exposures from July 2012 with circles marking the orbit prediction](figures/cfht.png)

*Canada–France–Hawaii Telescope, 18 July 2012. Each circle marks where the orbit puts the object. The gray pixels come from the telescope. Credit goes to the CFHT QSO Team, Florence Durret’s program 12BF03 and CADC.*

I left these images out of the orbit fit. Over 48 minutes the faint point moved **1.19 arcseconds southwest**. The forecast called for **1.22 arcseconds**. An arcsecond spans 1/3,600 of a degree. Noise can mimic motion this small, so I treat this as a possible earlier sighting.

## Can the Chilean observations predict the Subaru positions?

I fit an orbit using only positions from the Blanco telescope in Chile, then ran the orbit backward. The largest miss among the 14 Subaru positions tells us how much the answer depends on which nights we trust.

| Blanco nights in the fit | Largest miss at Subaru |
|---|---:|
| [2017 and 2018](figures/blanco-2017-18.png) plus [2019](figures/blanco-2019.png) | 38.80″ |
| Add [two September 2021 nights](figures/blanco-2021.png) | 0.68″ |
| Add two weaker November 2021 nights | 0.61″ |

The September pair matters. A nearby star complicates one measurement, and I used Subaru to choose where to look in Chile. That gives the backward test a head start. A strong next test would use a new night, with a prediction on record before anyone inspects the images. A clear moving source on an incompatible path would challenge the proposed match.

## Check the evidence

- [Methods and failure tests](METHODS.md) explain how I chose the points and where a false match could enter.
- [Sky positions](data/positions.csv) and [22 detector downloads](data/images.csv) let others check the measurements.
- [Orbit results](results/orbit.json) include the position and velocity of the candidate and the error at each observation.
- [First validation pass](validation/search1_itf_summary.md) searched the Minor Planet Center's full Isolated Tracklet File (8,875,325 observations, 14 December 2026) and found no fifth tracklet for this orbit. A [catalog cross-match](validation/search2_catalogs_summary.md) against all 1,599,614 designated objects in MPCORB and the 1,257 objects in OSSOS VII found no prior designation. These are scoped negatives. They rule out an existing designation under another name in the catalogs checked. They do not prove the object is real. On 14 December 2026 the MPC still listed all 14 Subaru measurements as isolated, with no designation.

To repeat the fits from the table, use Python 3.14 in a fresh environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python orbit.py > check.json
```

Compare the four maxima for Subaru and CFHT with [the reference output](results/orbit.json). Allow for small numerical differences. The script starts from sky positions. It does not repeat the archive search or measure the images.

## Repeat the follow-up analyses

The [size estimate](size/README.md) uses the base environment above. For the [catalog comparison](population/README.md) and [gravity calculations](dynamics/README.md), install the additional packages and download the [JPL planetary positions](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp). Each analysis includes its inputs or source links, commands and numerical results.

```sh
python -m pip install -r requirements-analysis.txt
```

[Version 1.0.0](https://github.com/sandover/subaru-34/releases/tag/v1.0.0) preserves the original claim. Version 1.1.0 adds these analyses using the same observations.

**Citation** · Harvey, Brandon (2026). *Subaru 34 · A candidate world beyond Neptune*. [Evidence release 1.1.0](https://github.com/sandover/subaru-34/releases/tag/v1.1.0).
