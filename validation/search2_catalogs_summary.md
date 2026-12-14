# Could Subaru 34 already have a name?

**I found no matching catalog orbit. A prior identification remains possible.** The [MPC response on 14 December 2026](wamo_2026-12-14.txt) lists all 14 Subaru positions as isolated. That tells us how the MPC recorded these measurements. Another observer could have reported the same object on different nights.

## Three dates on one path

I compared predicted positions with [C1, H430117-6 and D3](../data/positions.csv) on 18 July 2012, 22 July 2015 and 4 September 2019. A match needs to explain the motion across years.

| Test | Result |
|---|---|
| [MPCORB](mpcorb_xmatch.py), 1,599,614 entries in the 14 December snapshot | A calculation using the Sun's gravity alone put [ten orbits](mpcorb_stageB.csv) within two degrees on all three dates. After adding planetary gravity, [each missed](mpcorb_stageC.csv) at least one of the 21 fit positions by more than a degree. |
| [JPL comparison](../encounters/matches.csv), 8,482 usable distant orbits | I included giant-planet gravity from the start, skipping the two-degree filter. Even the closest competitor by worst miss, 2015 NU61, missed one date by 3,479 arcseconds. |
| [OSSOS VII](https://arxiv.org/abs/1805.11740), 1,257 entries | The [two-body calculation](ossos_xmatch.py) put the nearest object 3.35° away at its closest of the three dates. In a check against the catalog’s own discovery positions, the largest error was 424 arcseconds, about 0.12°. |

The [direct test of original measurements](checks/README.md) matters because an orbit based on a few days of observations can give a poor prediction. In comparable tests, the catalog search missed two known identities among 170 objects with short histories. These counts cannot tell us the probability that Subaru 34 is new.

## Correction to the 2019 asteroid comparison

The [initial calculation](mpcorb_stats.log) placed asteroid 100126 (1993 QK7) 14 arcseconds away. It failed the other dates, so the program never refined that estimate. [JPL Horizons](checks/anchor.json) places it **4,350 arcseconds away**, about 1.21°, at the D3 time from Earth's center. The [six telescope viewpoints](checks/comparison.csv) give 4,337–4,365 arcseconds. I withdraw the earlier description of a close pass. Both calculations reject this asteroid as the source.

## Coverage and reproduction

I could not retrieve the DES Y6 orbital catalog for a separate comparison. The MPC search covers objects to the extent that its snapshot includes them under their designations. The same limitation applies to Pan-STARRS. [A search targeting much larger distances](https://arxiv.org/abs/2506.02144) has a different selection function. Distance and brightness arguments alone cannot exclude every unpublished or unlinked object.

From this directory run `python mpcorb_xmatch.py` with [MPCORB.DAT.gz](https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz) in downloads/ and `python ossos_xmatch.py` with the two OSSOS tables in downloads/Supplementary_Materials/Table 3 TNO tables/. The [control results](checks/identity.json) include the MPCORB snapshot hash. Run `python anchor.py` in checks/ to verify the asteroid correction from the saved JPL response. The [encounter analysis](../encounters/README.md) includes instructions for the JPL catalog comparison.
