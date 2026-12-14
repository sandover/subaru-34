# Did the Minor Planet Center record another night?

**The search recovered the four Subaru groups we started with. It found no additional measurement within 60 arcseconds of the predicted path.** That leaves the proposed link open. It gives us no new night.

The [repeat search](checks/expanded.md) uses a later snapshot with a wider date range and stricter coordinate checks. It also finds only the original groups.

A tracklet is a short series of measurements of a moving dot. The MPC keeps groups that lack an identification in its [Isolated Tracklet File](https://minorplanetcenter.net/iau/ITF/itf.txt.gz). The 14 December 2026 download contained 8,933,159 lines (129,200,162 compressed bytes).

| Selection | Rows |
|---|---:|
| No usable coordinate pair | 37,185 |
| Coordinates outside the calculation’s date range | 20,649 |
| Coordinates tested, modified Julian dates 43850–61380 inclusive | 8,875,325 |

The [parser](itf_pipeline.py) reproduced all 14 Subaru positions to four decimal places in arcseconds. The [orbit calculation](ephemeris.py) uses the 21-position fit, Earth's center as the viewpoint and a correction for light travel time. At these distances the observer's location on Earth shifts the prediction by a fraction of an arcsecond. The search compared each usable measurement with the predicted sky position at that time.

Within 900 arcseconds, the search found [977 measurements](itf_hits.csv) in [283 groups](itf_groups.csv). The largest miss in each original Subaru group ranged from 0.17 to 0.27 arcseconds. The next closest group by that measure missed by 68.2 arcseconds. Two comparison paths shifted two degrees east or south returned 639 and 281 measurements. The density of moving objects varies across these fields, so those counts cannot establish a false alarm rate.

To repeat the search, put the decompressed snapshot in this directory as itf.txt and run `python itf_pipeline.py`. Start without a cached itf_obs.npz when changing snapshots. The MPC updates the file. [Original run log](itf_pipeline.log) · [Status of the 14 observations](wamo_2026-12-14.txt)
