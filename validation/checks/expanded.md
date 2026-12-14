# Could a poorly known object account for the sightings?

**No measured position in the expanded sample comes closer than 518 arcseconds to the predicted path.** That gap spans more than a quarter of the Moon’s apparent width. The test compares the direction to each object at the time a telescope recorded it. That avoids trusting a long extrapolation of an orbit that astronomers measured for only a few days.

| Selection | Names checked | Position records |
|---|---:|---:|
| JPL lists at most 30 days of observations | 1,443 of 1,444 | 24,369 |
| JPL leaves the span blank | 366 of 366 | 9,440 |
| Combined with the earlier 465, counting each name once | 2,008 | 44,296 |

The first two groups overlap the earlier sample. I added 1,543 names and expanded the accepted measurement formats. The [JPL snapshot](../../population/README.md) determines the groups. Some [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) extend beyond JPL's dates. The closest record came from 2015 NU61 on 7 September 2016. At 13 of the 14 original Subaru times, I found at least one other measurement from the same telescope within two seconds. None of those 54 records fits Subaru 34.

The MPC service could not resolve 2026 RY158. A separate [nominal orbit calculation](../../encounters/dates.py) places it 98.61° and 99.06° away on its first and last dates. This leaves one gap in the direct measurement check.

## What else did the isolated file contain?

A fresh [MPC download](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) on 14 December contained 8,931,918 lines. It differs from the [earlier snapshot](../search1_itf_summary.md). I extended the time window and required valid coordinate ranges. Of 8,801,214 positions, the only 14 within 60 arcseconds belong to the original four Subaru groups. The closest other point, H489651, missed by 60.16 arcseconds and moved about ten times too fast. None of the 20,592 positions outside the earlier date window came within 900 arcseconds.

The scan skipped 37,337 observer-location lines, four dates outside the model and 93,363 rows with unusable coordinates. The last group has values above 23 in the hour field of right ascension. I did not guess replacement coordinates. The counts from the two snapshots overlap and must not be added together.

## Repeat

Run `python expand.py` in this directory with the base dependencies. It combines the [earlier sample](README.md) with [additional MPC responses](additional.json.gz). The [results](expanded.json) give the closest records and all 14 Subaru time comparisons. The optional --fetch flag requests missing objects from the current MPC service. Use a separate checkout to preserve the snapshot.

The comparison uses a light-time correction and positions from Earth's center. It treats 66 space-based measurements as a coarse screen only. Their smallest miss exceeds 20°. It omits continuation lines and records with X or x flags. Neither this sample nor the best-fit orbit comparison excludes every prior identity.

Run `python sweep.py /path/to/itf.txt.gz` to repeat the isolated-file search. Compare the file hash with [the saved results](sweep.json) before comparing counts. The scan uses a fixed 69.184-second time conversion and a geocentric viewpoint. Those approximations limit precision, especially for spacecraft. The time window extends from modified Julian date 15020 to 62000.
