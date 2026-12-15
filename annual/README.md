# Can the other years predict each observing season?

**The reference orbit predicts all four measurements filed for July 2012 within 0.224″.** This checks the actual [T14 measurements](../astrometry/filed-2012.psv). The original orbit check used slightly different centers on the same images and observatory code 568. Keep those two reductions separate. Neither enters the 21-position fit.

I also removed each year of the [reference data](../data/positions.csv) in turn. The largest individual miss comes from predicting 2021 without any of its four positions. The 2016 pair agrees within 0.10″ when I leave it out. The Chilean searches used the Subaru sightings to choose positions. Even when I omit 2016, that selection still influences the prediction. This test measures internal agreement and cannot establish a discovery or a probability of a chance link.

| Year tested | Positions fitted | Positions tested | RMS miss | Largest miss | Largest miss with nightly errors |
|---|---:|---:|---:|---:|---:|
| 2012 | 21 | 4 | 0.157″ | 0.223″ | 0.195″ |
| 2015 | 9 | 12 | 0.173″ | 0.266″ | 0.303″ |
| 2016 | 19 | 2 | 0.079″ | 0.096″ | 0.100″ |
| 2017 | 20 | 1 | 0.250″ | 0.250″ | 0.254″ |
| 2018 | 20 | 1 | 0.078″ | 0.078″ | 0.073″ |
| 2019 | 20 | 1 | 0.244″ | 0.244″ | 0.246″ |
| 2021 | 17 | 4 | 0.410″ | 0.566″ | 0.621″ |

RMS is the root mean square angular separation across the withheld positions. Both error models use each reference row’s per-axis uncertainty and the filed RA and Dec errors as east and north uncertainties. The last column adds a shared 0.15″ per coordinate on each UTC night, allowing measurements from the same night to shift together. Both treat different nights as independent. A common error across a survey or mistaken source identity could invalidate that model.

## Reproduce

Run `python annual/check.py --verify` from the repository root with the base dependencies. Omit the switch to regenerate [the full results](results.json). Each refit starts at the published solution, keeps its local derivative fixed and reintegrates after each correction using [the reference force model](../orbit.py). The [T14 site constants](T14.txt) follow the [MPC observatory list](https://minorplanetcenter.net/iau/lists/ObsCodes.html). C1–C4 supply only date and timestamp checks here. Their original measured coordinates never enter the test.

For each year the output gives prediction minus measurement in east, north order. The prediction covariance includes the linear propagation of training errors plus errors for the held-out measurements. The cost is the squared length of the residual after whitening with that covariance. Overlapping training sets make the rows dependent. Do not combine their costs. See [sky-patch controls](../chain-test/README.md) and the [catalog replay](../validation/replay/README.md) for complementary tests of chance matches.
