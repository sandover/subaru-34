# Single-exposure test for 4 September 2019

Question: do the six individual DECam images locate the proposed source without fitting one trajectory? Earlier work already found a joint signal and estimated its brightness. This test reuses those images.

1. Use the same sky window on every detector, centered on the mean of the six earlier orbital predictions. Search ±2.2 arcseconds east and north. This covers the roughly three arcseconds of motion plus a margin. Apply the same test to 2013 RG158 in four other frames with the box centered on its mean JPL position.
2. Refit detector coordinates to Gaia. Fit a point-source profile plus a tilted background in the native pixels. Pick the strongest peak without using a per-image forecast, a velocity or the times of the other frames. Record the offset from the forecast after picking the peak.
3. Repeat on nearby sky. Inject sources at the earlier joint-fit brightness at random positions within ±1.7 arcseconds on both axes. Count a recovery within 0.4 arcsecond. Report how often a nearby comparison region gives as strong a peak without injection.
4. Use the previous CFHT screening rules. Require an interior peak at least four times the local fixed-position scatter and recovery of at least two thirds of injections in that frame. Require at least three passing positions consistent with a common motion and spanning at least 30 minutes before preparing a draft. Check the known object first. No single threshold proves an identification.

## Follow-up after seeing the peaks

All six peaks fell close to the predicted path. Compare their root-mean-square distance from the forecast with the same statistic in nearby off-target regions. Use a 10″ grid to ±200″ in each direction, require each region to fall on all six active detectors and exclude the center. Count all finite cutouts and repeat after removing patches containing pixels more than ten local scatter units from the patch median. Each comparison follows the same sky across all six exposures. Compare the fitted velocity of the six peaks with the prediction as a descriptive check only. This follow-up cannot change the individual pass rules.
