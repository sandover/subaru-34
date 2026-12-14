# How common is the Subaru 34 orbit?

If the observations belong to one object, Subaru 34 has an elongated orbit that stays close to the plane of the planets and approaches Neptune’s distance from the Sun. We found **32 broadly similar orbits among 8,482 JPL entries** in a comparison centered on the Solar System’s center of mass. Six fall within a tighter window, and their observations span 1–35 days. Among 3,658 entries that pass our orbit precision cut, 13 fall in the broad window and zero fall in the tight one. The combination is uncommon in the published catalog. [JPL SBDB query](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html)

The nominal fit puts Subaru 34 about 42 au from the Sun in September 2018. The orbit implied by that fit ranges from roughly 31 au to 87 au and takes approximately 449 years to complete. Its inclination is 4.46°. At the 2026 comparison date, 82.8% of the full barycentric sample has a smaller semimajor axis and 84.7% has lower eccentricity. About 15.7% has a lower perihelion and 26.6% is less inclined. The main distinction is the shape of the orbit at this low inclination. The initial distance alone provides little context.

| Frame and date for the Subaru fit | Semimajor axis (au) | Eccentricity | Perihelion (au) | Inclination |
| --- | ---: | ---: | ---: | ---: |
| Sun-centered, 2018-09-17 TDB | 58.47849 | 0.471907 | 30.88210 | 4.47583° |
| Barycentric, 2018-09-17 TDB | 58.69464 | 0.474566 | 30.84014 | 4.46441° |
| Sun-centered, 2026-06-09 TDB | 58.98643 | 0.477831 | 30.80086 | 4.46134° |
| Barycentric, 2026-06-09 TDB | 58.69384 | 0.474618 | 30.83670 | 4.46535° |

## Orbit comparisons

The broad window takes semimajor axis 55–62 au, perihelion 29–33 au and inclination below 8°. The tight window takes differences of at most 2 au in semimajor axis, 1 au in perihelion and 2° in inclination from the 2026 Subaru fit. Expanding those differences to 5 au, 2 au and 5° gives 55 entries in the full barycentric comparison and 21 in the precision subset. The counts vary with the tolerances.

| Sample | Entries | Broad window | Tight window |
| --- | ---: | ---: | ---: |
| All JPL TNOs, Sun-centered | 8,483 | 30 | 6 |
| All JPL TNOs with orbital phase, barycentric | 8,482 | 32 | 6 |
| JPL precision subset, Sun-centered | 3,658 | 12 | 0 |
| JPL precision subset, barycentric | 3,658 | 13 | 0 |
| Same epoch, Sun-centered | 6,709 | 22 | 2 |
| Same epoch, barycentric | 6,709 | 24 | 2 |

- **2000 SR331** is the closest well-measured match by semimajor axis, perihelion and inclination and the closest by the metric that also uses orbit orientation. Its barycentric orbit has semimajor axis 55.384 au, eccentricity 0.438, perihelion 31.141 au and inclination 4.257°. Its orbit pole is 0.71° from Subaru 34’s and its perihelion direction is 2.22° away. JPL uses a 7,739-day arc. Published integrations identify 2000 SR331 as a 5:2 Neptune resonator. A similar tilt and perihelion can occur at different orbital periods and with different histories of encounters with Neptune. [A study of Neptune’s 5:2 resonance](https://iopscience.iop.org/article/10.3847/1538-3881/aac9c3)
- **2006 BS284** is the closest well-measured match if we use eccentricity in place of perihelion. Its barycentric orbit has semimajor axis 59.594 au, eccentricity 0.439 and inclination 4.574°. Its perihelion is farther out at 33.427 au, and the perihelion direction differs by about 140°.
- **2020 KX53** has the closest nominal semimajor axis, perihelion and inclination among all JPL entries. Its barycentric values are 57.546 au, 30.791 au and 4.000°. JPL uses 29 days of observations and reports a formal Sun-centered semimajor-axis uncertainty of 709 au. Its nominal rank has little value as a physical comparison. The only tight matches at the common epoch, 2025 MF397 and 2025 ON737, have arcs of 32 and 30 days.

The [JPL snapshot](jpl-sbdb-tno.json.gz) includes every row returned by the unpaginated `sb-class=TNO` query on December 13, 2026 Pacific time. All 8,483 SPK IDs are unique. JPL assigns this code using semimajor axis beyond 30.1 au. One circular fit, 2002 PD153, lacks orbital phase, so the barycentric comparison has 8,482 entries. JPL supplies individual epochs for 1,774 entries outside the most common date. Our full comparison uses those native epochs and our same-epoch check uses the 6,709 at JD 2461200.5 TDB. [JPL class definitions](https://ssd-api.jpl.nasa.gov/doc/sbdb_filter.html) · [JPL element conventions](https://ssd-api.jpl.nasa.gov/doc/sbdb.html)

The separate [MPC cross-check](mpc-crosscheck.json) yields 8,394 unique names or numbers, 8,389 shared with JPL. None of the five additional MPC orbits enters the broad window. Four have JPL alternative fits in the Centaur class. The fifth, 2018 RW137, has no JPL match by designation. The MPC fit gives it a semimajor axis of 59.650 au, perihelion of 34.169 au and inclination of 19.946°. [MPC list API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/list/) · [MPC orbits API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-orb/)

## What limits the comparison?

The 3,658-object precision cut requires an arc of at least 730 days and reported one-sigma errors of at most 0.3 au in semimajor axis and perihelion, 0.01 in eccentricity and 0.2° in inclination. It uses the published Sun-centered errors for both comparisons. JPL omits a semimajor-axis error for 2,447 entries. The cut helps distinguish measured orbital neighbors from nominal short-arc neighbors.

The `first_21` estimate uses the Subaru and Blanco positions and holds out CFHT. Substituting `first_5` or `first_7` changes the 2018 Sun-centered semimajor axis by no more than 0.009 au and perihelion by no more than 0.005 au. The published `first_3` trial predicts later positions poorly and gives a substantially different orbit. With the 21 positions, the formal one-sigma values under the published independent-error model are 0.0255 au in semimajor axis, 0.00027 in eccentricity, 0.0041 au in perihelion and 0.00026° in inclination. Giving each same-weight Subaru night the weight of one measurement, then dropping each of the 11 nights in turn, yields semimajor axes of 58.4768–58.4853 au and perihelia of 30.8810–30.8824 au. These checks condition on the linkage and the chosen image sources. They cannot measure how often a search picks the wrong source. [Published Subaru 34 methods](https://github.com/sandover/subaru-34/blob/a25877555561975ba5235da32a9e1a017641c35f/METHODS.md)

Surveys preferentially detect brighter objects and many cover the sky near the ecliptic. Highly elongated orbits are generally easier to detect near perihelion. Follow-up coverage also varies. The percentages here describe the catalog on the retrieval date. Inferring intrinsic population frequencies would require a survey selection model. Establishing a dynamical class takes numerical integrations, since an instantaneous period ratio or similar catalog orbit cannot establish resonance or scattering. [LiDO survey](https://iopscience.iop.org/article/10.3847/PSJ/aeb6c7) · [OSSOS scattering population](https://pmc.ncbi.nlm.nih.gov/articles/PMC6677154/) · [OSSOS distant resonances](https://iopscience.iop.org/article/10.3847/PSJ/ac67e0)

## Repeat the comparison

Install the [analysis dependencies](../README.md#repeat-the-follow-up-analyses). From this directory, use the included orbit and the [JPL DE440s ephemeris](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp) (SHA-256 `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2`).

```sh
python compare.py --ephemeris /path/to/de440s.bsp
python crosscheck_mpc.py
```

The [results file](results.json) records epochs, counts, the 10 closest neighbors under each ranking and all fit sensitivities. The code converts Subaru’s equatorial state into the IAU76/80 J2000 ecliptic. For each JPL row it reconstructs a heliocentric state, adds the DE440s Sun’s position and velocity at the row’s epoch and derives barycentric elements using the Sun and planets’ combined mass. It uses the public orbit model for the night deletions and DE440s planetary positions to integrate Subaru’s nominal state to the common epoch.

The two shape rankings sum squared differences in log semimajor axis (scale `ln(1.1)`), inclination (5°) and either eccentricity (0.05) or perihelion (2 au). The orientation ranking uses eccentricity and replaces the inclination term with the angle between the orbit poles (5° scale) and the angle between the directions to perihelion (20° scale). The rankings ignore orbital phase and do not test identity. Use `--refresh` to update the JPL snapshot and recalculate it. The frozen MPC responses keep the coverage check repeatable. [JPL retrieval record](jpl-sbdb-retrieval.json)
