# How big could Subaru 34 be?

**If these detections belong to the same object, Subaru 34 is about 110 km across at a red geometric albedo of 0.10.** The two calibrated Blanco images give an absolute magnitude of `H_r = 7.71 (+0.18/−0.15)` in DECam's red band. The same brightness implies 78–156 km for albedos of 0.20–0.05. The images constrain the product of reflecting area and albedo, so the range depends on which surfaces we assume.

| Red geometric albedo | Diameter (km) | Photometry and solar calibration, approximate 1σ (km) |
| ---: | ---: | ---: |
| 0.04 | 175 | 161–187 |
| 0.05 | 156 | 144–168 |
| 0.08 | 123 | 114–132 |
| 0.10 | 110 | 102–118 |
| 0.15 | 90 | 83–97 |
| 0.20 | 78 | 72–84 |
| 0.25 | 70 | 64–75 |

The albedos are examples. Thermal studies of other trans-Neptunian objects find dark and bright surfaces, with clusters near visual geometric albedos of 0.05 and 0.15. Subaru 34's geometric albedo in red light remains unknown. [Lacerda et al. (2014)](https://arxiv.org/abs/1406.1420)

## Two calibrated Blanco images

| Night (UTC) | Exposure | Apparent DECam r (AB mag) | Sun distance (au) | Earth distance (au) | Phase angle | Absolute r (AB mag) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2017 Nov 15 | 696285 | 23.91 ± 0.21 | 42.35 | 41.83 | 1.145° | 7.55 |
| 2018 Sep 17 | 774742 | 24.04 ± 0.26 | 41.99 | 40.98 | 0.072° | 7.86 |

The input fluxes come from point-source fits at the saved forecast positions. Pan-STARRS stars set the zero point via a DECam color transformation. The 2018 fit includes a nearby galaxy. I used the local pixel errors and a 0.03 mag calibration allowance per exposure, as in the original analysis. The 2019 detection uses a narrow filter, and the 2021 analysis centers on difference-image and recovery tests. I used the two nights with calibrated broad-band red fluxes as the basis of the estimate. [Blanco input measurements](photometry.json)

I propagated the 21-position orbit under solar gravity, using Astropy's Earth position and accounting for light travel time. I reduced each apparent magnitude to unit distances and zero phase with `H_r = m_r − 5 log10(r Δ) − β α`, where `r` and `Δ` are distances in au and `α` is the Sun–object–Earth angle in degrees. I adopted `β = 0.10 mag/degree`, the median visible-band slope in a published sample. I averaged the corresponding corrected fluxes with inverse-variance weights and transformed the resulting flux interval back to magnitude. [Orbit state](../results/orbit.json) · [Álvarez-Candal et al. (2016)](https://arxiv.org/abs/1511.09401)

In DECam r the Sun would have apparent AB magnitude −26.96 at 1 au. For a sphere of diameter `D` and red geometric albedo `p_r`, reflected light gives `D √p_r = (2 au) × 10^[(m_sun,r − H_r)/5] = 34.90 km`. The diameter intervals add 0.02 mag for the solar calibration. A phase slope of 0–0.20 mag/degree shifts the result to `H_r = 7.66–7.76`. The other published orbit fits change the DECam estimate by at most 0.007 mag. Measuring at the image-fitted centers gives `H_r = 7.65`. Allowing an additional independent 0.20 mag of scatter per night widens the photometric interval to 7.52–7.96. The sample cannot measure rotational variation, and the quoted intervals leave out the effects of selecting these images and the uncertainty in the link. [Willmer solar magnitudes, DES_r row](https://mips.as.arizona.edu/~cnaw/sun) · [Reflected-light relation](https://arxiv.org/pdf/1411.7953#page=2)

## Checks from Hawaii

| Observation | Apparent red magnitude | Equivalent DECam absolute r | Diameter at red albedo 0.10 |
| --- | ---: | ---: | ---: |
| CFHT, 2012 Jul 18, tentative | 24.47 ± 0.17 | 7.87 | 102 km |
| Subaru, 2015 Jul 15, three exposures | 24.6–24.9 | 8.11–8.41 | 80–92 km |
| Subaru, 2016 Sep 7, two exposures | 24.1–24.3 | 7.78–7.98 | 97–107 km |

The 2012 result uses four CFHT frames after subtraction of the static sky. The 0.17 mag error comes from the robust scatter of 48 translated tracks and leaves out uncertainty in the brightness scale and background subtraction. The CFHT photometry uses a Pan-STARRS red zero point, so I used the Pan-STARRS solar r magnitude, −26.93, for this approximate comparison. The 2012 result agrees with the Blanco estimate if the point belongs to Subaru 34. The CFHT motion test leaves that link tentative. [CFHT flux and comparison samples](photometry.json) · [Willmer solar magnitudes, PS1_r row](https://mips.as.arizona.edu/~cnaw/sun)

The Subaru measurements come from the original MPC records. They give an independent photometric check with the same orbit geometry. The records give magnitudes to one decimal place and carry no photometric errors. I used the HSC-r2 solar magnitude of −26.93 for September 2016 and the Pan-STARRS r value as a proxy for the older July 2015 HSC-r response. The equivalent DECam magnitudes assume the same geometric albedo across the red filters. The 2016 values are close to Blanco's. The 2015 values are 0.40–0.70 mag fainter, so the older photometry leaves room for rotation, a calibration offset or a difference in the detections. [Original Subaru records](../data/subaru.json) · [Subaru filter change](https://subarutelescope.org/Instruments/HSC/sensitivity.html) · [Willmer solar magnitudes, HSC_r2 row](https://mips.as.arizona.edu/~cnaw/sun)

## Repeat the calculation

From the root of this repository, install the [base requirements](../requirements.txt) and run the command below. The script starts from [measured fluxes](photometry.json), [Subaru records](../data/subaru.json) and [the fitted orbit](../results/orbit.json). It writes [results.json](results.json). The [detector index](../data/images.csv) identifies the source images. Repeating the image reductions requires separate work.

```sh
python size/estimate.py
```
