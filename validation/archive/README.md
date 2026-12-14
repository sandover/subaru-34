# How far back can we see it?

**No convincing sighting emerged before 2012.** An image can cover the right place and still miss the object. A larger magnitude number means fainter light. To test the prediction, the image needs to reach at least the expected magnitude.

| Images | Measured sensitivity | What the orbit and brightness suggest |
|---|---|---|
| [Mount Stromlo](macho-depth.json), 24 July, 30 August and 1 September 2002 | Five red images together could reach about 21.64 under favorable assumptions | About 24.54, roughly 14 times fainter than the limit |
| [CPAPIR](cpapir.json), 14 September 2006 | Infrared J ≈ 16.92 from 163 nearby apertures | Signal at the prediction reached only 1.16 times the local noise. This filter uses a different magnitude scale. |
| [Pan-STARRS](pan-depth.json), 2009–2011 | Fifteen distinct red exposures together reach about 23.54 | About 24.16–24.24. The signal reached 1.94 times the noise. No independent night establishes motion. |

The red limits use five times the estimated noise on the AB magnitude scale. [Brightness forecasts](distance-scaling.json) scale the November 2017 Blanco measurement of 23.91 by the changing distances to Earth and the Sun. Rotation, illumination angle and filter differences can change the brightness.

I checked [Mount Stromlo exposures](macho-candidates.csv) against the individual detector boundaries and used nearby stars to calibrate the images. For Pan-STARRS, I retrieved 76 of 114 [requested cutouts](pan-downloads.json). Of those, 43 contained usable central pixels across all filters. I counted overlapping views of the same exposure only once. Stars and galaxies can contribute to the measured light. These checks cover specific images and leave gaps in the archive search.

The tables preserve the measurements and image identifiers. To repeat the infrared check, run `python cpapir.py IMAGE` here with the [original FITS image](https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/OMM/C060913_MBDS2_366scan28_J_SCIRED.fits). The other two tables summarize the image analysis.
