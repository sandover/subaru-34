# Catalog replay plan

Freeze before drawing. Use the original 49,097 slow groups, all stations.
Run unchanged first and require 128 triples, 55 cross-ID, 15 joint and
four held-middle passes, including the July 2015 triple. Shift every
station-night (floor UTC MJD minus 0.5) independently in a local tangent
plane, same displacement for all its measurements, fixed rates and times.
Use 256 whole catalogs per annulus, uniform area 20–80 and 90–240 arcsec,
NumPy default_rng([341215, band index starting at zero, draw starting at one]).
Keep them separate. No replacement of failures.

Repeat the 24–200 au, 2–45 day screen and original cross-ID cuts
(42 arcsec with rate compatibility, 1 arcsec joint RMS, 0.75 arcsec
endpoint prediction RMS). Count catalogs with any survivor. Give every
survivor a full local-night return search beyond 45 days in the same
shifted snapshot. Score the best return anywhere by the larger of
training and return RMS, comparing with Subaru 34's unrounded original
score. Also count any accepted return (2 and 1 arcsec cuts).
Report per-catalog frequencies and one-sided exact 95% upper bounds.
These retrospective benchmarks condition on the measured groups and
do not include archival image selection. A real three-night orbit plus
a spurious return requires a separate conditional check.
