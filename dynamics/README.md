# A possible turn in Subaru 34’s orbit in 2051

**Neptune would shorten the candidate’s orbital period by about 14 Earth years.** The model gives a closest separation of 1.86 astronomical units (about 279 million km) in early 2051. At that distance the pull is gentle. It acts for decades. This forecast requires additional sightings beyond the original four Subaru nights.

![Gravity experiment with and without Neptune’s mass](neptune.png)

The two curves compare the same starting positions. In the control, Neptune follows the Sun’s gravity but exerts no pull. From September 2018 to September 2118 the orbit’s semimajor axis (half its long diameter) falls by 1.208 au with Neptune and 0.005 au without it. The implied instantaneous orbital period falls from 449.4 to 435.6 years. The next full orbit can change further.

## How strong is the forecast?

- [Seventeen starting paths](initial.json) include the published fit, a refit allowing errors that observations on one night share, twelve random draws, and alternatives dropping November 2021, dropping all 2021, or adding CFHT. [IAS15](encounter.json) puts all minima between 1.860 and 1.865 au. This sample tests sensitivity to measurement errors and selected data choices.
- [A second calculation](verification.json) uses JPL DE440s planetary positions directly, including the inner planets, and a different numerical method. It gives 1.86287 au in March 2051. Agreement checks the mathematics. Both calculations start from the proposed identification.
- [Six separate orbit fits](stress.json) test how much each telescope contributes. With 500 local draws per fit, the central 95% of closest distances spans 1.860–1.866 au for Subaru plus Blanco, 1.857–1.871 au through 2019 and 1.858–1.867 au for Blanco alone. Subaru plus just the 2019 point gives 1.832–1.899 au. Dropping all Chilean points and adding the tentative 2012 CFHT positions to Subaru gives 1.858–1.894 au. The original search used Subaru to find the additional sightings and the tentative 2021 positions to locate the 2019 patch. These subsets share selection effects. The draws omit the possibility of an incorrect match.
- **Subaru alone cannot predict the pass.** Its unconstrained best fit even exceeds escape speed. Four nights leave the speed along the line of sight poorly determined. A local Gaussian approximation to that short arc cannot characterize the full family of orbits. The result gives no reason to call the object interstellar.

## Is this common?

I chose a 30-year interval containing the predicted pass after seeing the candidate’s path. Starting 9 June 2026, I propagated the best available orbit of each object in the [JPL TNO snapshot](../population/jpl-sbdb-tno.json.gz). Of 8,483 entries, 2002 PD153 lacks the angle needed to locate it on its path. I transformed each of the remaining orbits from its catalog epoch to the common start. I sampled planet separations every 0.1 year.

[Six catalog paths](frequency.json) come within 3 au. None of the 8,482 nominal paths comes inside 1.863 au during that window. The nearest, 2025 NS563, reaches 1.880 au at the start. Its 72 days of observations leave considerable uncertainty. Starting one year earlier puts that same object closer than Subaru 34. Extending the window to 100 years gives eight closer approaches. The comparison excludes other small-body classes, and catalog surveillance favors certain orbits and dates. **The rank depends on the window.** The counts describe nominal paths only.

## Does it keep time with Neptune?

A resonance would keep a combination of orbital angles swinging within a limited range. For an exterior p:q resonance I tested p times the candidate’s mean longitude minus q times Neptune’s mean longitude minus (p − q) times the candidate’s longitude of perihelion. With [a known 5:2 example, 2000 SR331](https://doi.org/10.3847/1538-3881/aac9c3), the angle spans only 120° over two million years. The same test on the candidate finds no robust long-term lock.

The [10-million-year experiment](diagnostics.json) samples every 100 years. The 8:3 angle stays within one turn for 16 of 17 paths during the first 10,000 years, three over 100,000 years and none over two million years. A partial turn could mean slow drift or temporary trapping. For 5:2, 11:4, 19:7 and 30:11, all 17 span at least one turn within 10,000 years. This screen covers the principal eccentricity angles only.

All 17 paths change semimajor axis by more than 1.5 au from their starting values within 1.23 million years in the quarter-year run. This favors [gravitational scattering](https://doi.org/10.3847/1538-3881/ab2383). The half-year check leaves one path under that threshold at two million years. All 17 cross it in the backward experiment within 100,000 years. Chaos and the fixed integration step limit predictions during later close encounters. Avoid inferring precise future or past events from the million-year runs. See [Yu, Murray-Clay & Volk on temporary resonances](https://doi.org/10.3847/1538-3881/aac6cd).

## Reproduce

Install the [analysis dependencies](../README.md#repeat-the-follow-up-analyses). This release includes the original orbit and its measurements. Use [JPL DE440s](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp) with SHA-256 `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2`. Run from this directory with the absolute kernel path in the shell variable `K`. The chart also needs rsvg-convert.

```sh
python initial.py "$K"
python encounter.py
python verify.py "$K"
python stress.py "$K"
python frequency.py "$K"
python chart.py
work=$(mktemp -d)
python integrate.py .25 10000000 "$work"/s34long.npz
python integrate.py .5 2000000 "$work"/s34forward.npz
python integrate.py -.5 2000000 "$work"/s34back.npz
python integrate.py .25 2000000 "$work"/s34fine.npz
python summarize.py "$work"/s34long.npz "$work"/s34forward.npz "$work"/s34back.npz "$work"/s34fine.npz
```

The initial fit uses first-order least squares around the public state, the original coordinate errors plus 0.15″ shared per UTC night, and 0.20″ per CFHT coordinate in that variant. The stress test refits nonlinearly. The integrations use the solar system barycenter, ecliptic J2000 axes, four giant planets, and the combined mass and center of the Sun and inner planets. The candidate contributes no mass. [REBOUND](https://rebound.readthedocs.io/) supplies IAS15 for the century check and WHFast for the longer runs. The independent DOP853 check uses Sun and planetary forces from DE440s with Earth and Moon together.
