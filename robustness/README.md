# Can two sets of six nights predict each other?

**Each set predicts the same pass by Neptune in 2051, about 279 million km away.** The two fits share no observing dates. The original search used clues across dates to choose the dots, so a mistaken identification could still explain the agreement.

- **Group A** uses Subaru’s four nights in 2015–16, the four tentative CFHT positions from July 18, 2012 and the Blanco position from September 4, 2019. It predicts all six remaining Blanco positions within 0.333 arcseconds.
- **Group B** uses Blanco’s 2017, 2018 and four 2021 nights. It predicts all 14 Subaru positions within 0.618 arcseconds, the 2019 Blanco position within 0.182 and the four CFHT positions within 1.046.

![Largest miss on each omitted night](misses.svg)

**The tentative CFHT night matters for precision.** Dropping it from A increases the largest 2021 miss from 0.33 to 2.56 arcseconds. The long axis of the November 2021 uncertainty ellipse grows from 0.72 to 7.78 arcseconds at one standard deviation. Even the larger miss fits that uncertainty.

## How far could a calibration error move the pass?

I shifted every night by 0.30 arcseconds, twice the assumed shared error scale. I chose a direction for each night that would increase Neptune’s closest distance most in a linear approximation, then reversed all shifts. I refit the orbit and integrated each case. One astronomical unit (au) spans the mean Earth–Sun distance.

| Fit | Original distance (au) | Two shift tests (au) | Years in the shift tests |
|---|---:|---:|---:|
| A | 1.8627 | 1.8552–1.8703 | 2051.17–2051.23 |
| B | 1.8625 | 1.8585–1.8666 | 2051.16–2051.20 |
| A without CFHT | 1.8572 | 1.8272–1.9269 | 2049.86–2053.02 |

These two directions test sensitivity. Other directions could give more extreme results, especially without CFHT. The [July test](../rubin/README.md) still needs fresh images.

## Check the calculation

Run `python -B split.py` and `python chart.py` here with the base dependencies from requirements.txt. The [public methods](https://github.com/sandover/subaru-34/blob/86b0428df644f001d33124b9d087ea9f0b583caf/METHODS.md) credit Subaru, COIAS contributors and the archive teams. Brandon Harvey proposed the linkage.

Both local fits start at the public 21-position solution. Each then adjusts six orbital coordinates using only its own measurements. I used the public coordinate errors, 0.20″ for CFHT and an extra 0.15″ per coordinate shared within each UTC night. The forecast errors combine the local orbit covariance and omitted measurement errors. [Results by position](results.json) give east and north offsets, prediction minus observation. The largest two-dimensional miss in A or B reaches 1.12 standard deviations. Forcing both groups onto one orbit adds 0.63 to the weighted sum of squared residuals, below the [planned threshold](plan.md) of 16.81. The joint cost of 8.39 for 44 degrees of freedom suggests generous errors or selection effects. These figures cannot give discovery odds.

I used the [saved planetary states](../dynamics/initial.json) and integrated the Sun with inner planet masses, four giant planets and a massless candidate for 60 years using DOP853. The public orbit gives 1.862869 au, matching the [DE440s check](../dynamics/verification.json) to six decimal places.
