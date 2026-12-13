# Subaru 34 · A candidate world beyond Neptune

**Brandon Harvey · 13 December 2026 · Proposed orbit, awaiting independent review**

I propose that four groups of Subaru observations trace **one object about 42 times as far from the Sun as Earth**. I also identify possible sightings in images from two other telescopes. If all the matches hold, the observations span July 2012 to November 2021.

Subaru took the original images. COIAS contributors reported the moving points. My contribution is the proposed link between those reports, the orbit analysis and the search for additional sightings. I used OpenAI Codex to help search the archives, write and run the analysis, and prepare this record.

| Subaru night (UTC) | Original report | Positions |
|---|---|---:|
| 15 July 2015 | H495293 | 3 |
| 22 July 2015 | H430117 | 5 |
| 23 July 2015 | H495294 | 4 |
| 7 September 2016 | H489648 | 2 |

On 13 December 2026 the Minor Planet Center (MPC) listed [all 14 measurements](data/subaru.json) as isolated and returned no designation. Another team may already know this object or have proposed the same link. **Subaru 34** refers to entry 34 in my search. It has no official standing. This release documents my analysis. Formal discovery credit remains open. The measurements cannot establish size, shape or dwarf planet status.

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

To repeat the fits from the table, use Python 3.14 in a fresh environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python orbit.py > check.json
```

Compare the four maxima for Subaru and CFHT with [the reference output](results/orbit.json). Allow for small numerical differences. The script starts from sky positions. It does not repeat the archive search or measure the images.

**Citation** · Harvey, Brandon (2026). *Subaru 34 · A candidate world beyond Neptune*. [Evidence release 1.0.0](https://github.com/sandover/subaru-34/releases/tag/v1.0.0).
