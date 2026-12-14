# Which other worlds come close to Neptune?

**If Subaru 34 follows our proposed orbit, it passes 1.86 Earth–Sun distances from Neptune in 2051.** Eight catalog paths bring other objects closer in our century-long calculation. Astronomers tracked each of those eight for 29 days or less. That short span leaves room for large errors decades later.

One example shows the risk. The best fit for 2025 OS190 passes just 0.51 Earth–Sun distances from Neptune in 2084. The uncertainty in the shape of that orbit is so large that 83 of 256 simulated variations fall outside our bound-orbit model. Even the remaining paths give widely different answers. We cannot assign a credible encounter probability from this approximation.

## Three useful comparisons

We scanned 8,482 nominal JPL paths from January 2027 for 100 Julian years. Among objects with at least 730 days of observations and less than 1% quoted fractional error in orbit size, three have a closest point inside the time window within four Earth–Sun distances (au). Each row gives the middle 90% of 256 variations using JPL's correlated uncertainties. The model omits systematic errors.

| Object | Year | Nominal distance (au) | 5th–95th percentile (au) |
|---|---:|---:|---:|
| 2016 QB135 | 2113 | 2.324 | 2.106–2.556 |
| 2002 GG166 | 2053 | 2.803 | 2.8030–2.8033 |
| 2013 NL24 | 2029 | 3.695 | 3.69518–3.69526 |

The final digits describe numerical spread only. For example, starting the 2016 QB135 calculation at a different orbit epoch changes the minimum by 0.0015 au. The 2053 passage makes 2002 GG166 a useful comparison near the time of our candidate's passage. A separate 2051 possibility, 2025 OW736, lacks a JPL covariance matrix. Survey selection, orbit quality and choice of dates all affect the rankings. [Subaru 34 gravity test and limitations](../dynamics/README.md)

## Could a catalog object explain the photographs?

I ran the same 8,482 orbits backward to three published positions without filtering by angular distance first. The closest competitor overall, 2015 NU61, missed by 3,479, 1,128 and 3,426 arcseconds in 2019, 2015 and 2012. Subaru 34's own fitted path came within 0.25 arcseconds at each date. The fit used the first two dates and the search targeted the third. This is a consistency check. A poorly known object's true orbit could differ greatly from its published one. [Ten closest paths by worst miss](matches.csv) · [Asteroid correction](../validation/search2_catalogs_summary.md)

## Repeat the checks

Use NumPy, Astropy, jplephem, REBOUND 4.4.11, and the DE440s kernel. From this directory run survey.py, clones.py, match.py and dates.py with the kernel path as the only argument.

- survey.py starts from the [JPL snapshot](../population/README.md), excludes one entry without mean anomaly, and integrates the Sun with inner planet masses included, four giant planets and massless objects. It samples every 0.1 year. [All minima inside 4 au](approaches.csv) include boundary cases.
- clones.py uses the five saved [JPL SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb.html) responses. It draws Gaussian variations at each covariance epoch and samples every 0.05 year. [Output](sensitivity.json) lists nominal, 5th, median and 95th percentile values. Only run fetch.py to replace the frozen inputs.
- match.py uses geocentric directions, first-order light time and the observed telescope positions. Parallax from Earth's surface matters at the subarcsecond level. Use this screen for large discrepancies only.

## Check against the nights astronomers actually observed

A short run of measurements can give a misleading forecast years away. We therefore compared each nominal orbit with Subaru 34 at noon on its own first and last recorded dates. The [date screen](at_observation.csv) covered 16,596 distinct object-date pairs across 8,482 entries. It skips incomplete dates and dates before JD 2433300. Noon approximates the observing time. The screen ranks follow-up work and cannot exclude a faulty catalog orbit.

I then used the [original MPC positions](nearby.json) for the five closest objects in that screen and the two failures from the [known-object trial](../validation/checks/README.md). The closest of 145 measurements lay 518 arcseconds away, about a quarter of the Moon's apparent width. Run dates.py with the kernel path, then observations.py without arguments. The latter uses the geocentric forecast in the public repository. Add --refresh only to fetch new MPC data.

| Object | Telescope positions | Smallest separation (arcseconds) |
|---|---:|---:|
| 2015 NS61 | 11 | 595 |
| 2016 QZ158 | 22 | 648 |
| 2016 RR105 | 48 | 962 |
| 2015 NU61 | 22 | 518 |
| 2015 OV213 | 16 | 1,481 |
| 2015 NY45 | 15 | 50,356 |
| 2016 EV402 | 11 | 462,846 |
