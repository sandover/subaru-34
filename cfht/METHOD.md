# How I found and checked the MegaCam images

[Open the offline notebook](Calibration.ipynb) · [See the images](../figures/cfht.png) · [Inspect the exposure IDs and dates](identity/exposures.json)

I asked whether a galaxy cluster survey caught a moving object in July 2012. The CFHT QSO team took the images for Florence Durret’s program 12BF03. I used the Canadian Astronomy Data Centre (CADC) [Solar System Object Image Search](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/) ([Gwyn, Hill & Kavelaars 2012](https://ui.adsabs.harvard.edu/abs/2012PASP..124..579G/abstract)). I used OpenAI Codex to develop and run this analysis.

## How I used the archive

1. I fitted a preliminary orbit to later observations. I searched the image index with orbital elements and a 180 arcsecond search radius, requesting detector names and predicted pixel coordinates. The elements below describe the search input. See [the main fit](../METHODS.md) for the current analysis.
2. I searched ten years separately for MegaCam and Hyper Suprime-Cam (2010–14 and 2022–26). My first parser expected Subaru-style IDs and missed MegaCam rows. I repeated the search after correcting it. I also ran an all-instrument search in 32 annual windows from 1995 through 2026. That repeated some coverage. I retained [2,161 index rows](replay/visits.csv). Rows can describe multiple products or neighboring detectors for one exposure.
3. In 2012 I found 26 MegaCam rows for 13 exposures. I kept detector predictions with −150 < x < 2200 pixels to allow for errors near the edge. I retrieved 14 individual detectors for 16 and 18 July via FITS extension cutouts. The [eight 18 July files](downloads.json) underpin this notebook. Other checks used additional chips. These counts describe saved products, not a log of every HTTP request.
4. I computed the midpoints from MJD-OBS plus half the exposure duration. My first pass added half the exposure to an index time that already represented the midpoint. Correcting this shifted the forecast by about 0.07 arcseconds. I used the corrected times for the report.

Search input from the saved request, with angles in degrees and semimajor axis in au

~~~text
epoch JD 2457219.08542916    a 58.4485076097    e 0.4741773817
i 4.4700041147    ascending node 203.5069323373
argument of perihelion 232.9504697843    mean anomaly 325.7477972165
~~~

## How I placed the stars

[plates.py](plates.py) starts from each detector’s FITS sky mapping. It estimates a common pixel offset from a histogram of star–peak differences, then narrows the matching radius from 32 to 1.5 pixels. It fits a linear correction first, then a quadratic in both axes. I used Pan-STARRS stars between magnitudes 16 and 21.7 in the exposure band, with an i-band PSF–Kron difference below 0.23 magnitude in absolute value.

[measure.py](cfht-centers/measure.py) remeasures the stars in 25 × 25 pixel patches, subtracts a local sky estimate and iterates a Gaussian-weighted center eight times. It rejects poor patches, reserves every fourth catalog star and refits with clipping radii of 2, 1.4 and 1 pixel. The initial offset estimate uses the field as a whole. The notebook repeats this final fit from the measured centers. It checks all coefficients and withheld star residuals against the saved results.

I also [checked against Gaia DR3](cfht-report/verify.py), moving the reference stars back to 2012 using their proper motions. Adding this check changes the northward rate by about 0.01 arcseconds per hour. The four red positions still trace a southwest path. I have yet to compare the fit with CFHTSG headers. My solution applies locally to these chips. I make no claim of improving the archive calibration generally.

## Replay without archive traffic

Run all cells in Calibration.ipynb with NumPy from the repository root or cfht directory. The notebook reads local files only. It does not repeat the moving-source extraction or Gaia star measurement. To start from pixels, use a local copy of the eight hash-matched files. From this directory run the following commands with the [Python dependencies](../requirements.txt). The last two commands regenerate local tables.

~~~sh
python cfht-centers/export_stars.py "$images"
python cfht-centers/measure.py "$images"
(cd cfht-report && python verify.py "$images" ../plates.json)
~~~

[Full controls and image instructions](README.md) · [What changes if I omit the last red frame](cfht-motion/README.md)

## What I would change in a new search

My original scripts allowed up to eight concurrent instrument queries, three annual index queries and four detector downloads within their respective jobs. I also tried a separate TAP metadata search. I lack a complete server log and cannot quantify the load. These settings describe my old code, not CADC guidance.

For this field I now reuse saved tables and chips. For new fields I plan one archive client at a time, a small initial query, local filtering and one retrieval per missing detector. I will save responses before parsing, stop on service errors and seek archive advice before a large run. I would welcome a recommended way to combine date ranges and match CFHTSG headers to individual extensions.
