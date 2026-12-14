# July 18, 2012 reporting decision

**Four red images give a consistent trail.** We chose the complete red sequence for the report. The green sequence supplies supporting evidence but only its last frame passed the individual image test. The report omits all green points and all predicted coordinates. The main orbit still uses 21 positions.

| Check | Result |
|---|---|
| [Known asteroids](../cfht-controls/README.md) | 17 positions inside the reference stars’ footprint agree with JPL to 0.172″ or better. Two outside miss by 0.35–0.47″. |
| [Independent peak measurements](../cfht-centers/README.md) | Four red peaks move 1.19″ southwest in 48 minutes. Each search used the same sky box for its color. |
| [Gaia comparison](plate-check.json) | 15–26 usable stars on each red chip. Median offsets below 0.019″ per axis. |
| [Stationary-source challenge](../cfht-motion/README.md) | The eight exposures favor motion even when a fixed point can vary. Removing the last red image erases the red-only advantage. |
| [Duplicate check](duplicates.json) | No match within 10″ and 60 seconds for the five surviving measurements under T14, 568 or 267. The known control returned correctly. |

Astrometry measures a position on the sky. B. Harvey submitted the four red positions on 14 December 2026. The MPC alone determines whether to accept the measurements. The chain of identifications across years remains a hypothesis. All our 2012 tests share photons and use a search region that we chose from the proposed path.

## Independent coordinate check

We retrieved 590 Gaia DR3 sources from NASA IRSA and corrected their positions from the 2016 reference epoch to July 2012 using their catalog motions. We measured usable stars within 300″ of the target, excluding saturated pixels and mismatches over 0.6″. The [comparison](plate-check.json) measures the local systematic offset of the Pan-STARRS solution. The two catalogs can include the same stars. Subtracting the Gaia offsets changes the red motion from 1.35″ west and 0.60″ south per hour to 1.35″ west and 0.61″ south. We kept the original Pan-STARRS measurements. The errors in the report assume the correct source and do not include all possible shared calibration errors.

## Reproduce

From this directory run `python verify.py FITS_DIRECTORY PLATES_JSON` with the eight detector images and the original plates.json. Run `python duplicate.py` to check the saved MPC response. Only use --refresh to request new data. Run stars.py only to replace the saved Gaia catalog.
