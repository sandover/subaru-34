# Validation Search 2 — Published TNO catalog cross-match

Date: 2026-12-14. Research only; nothing submitted or posted anywhere.

## Question

Is Subaru 34 already a designated object under another linkage? The
candidate's positions were tested against every designated object's orbit
(MPCORB), against the OSSOS VII catalog's own published elements, and —
with stated scope limits — against the DES Y6 and Pan-STARRS TNO lists.
Anchor epochs (candidate observed positions): MJD 56126.48546 (CFHT C1,
2012), MJD 57225.57918 (Subaru H430117, 2015), MJD 58730.30748 (Blanco D3,
2019). A real match must sit within arcseconds at *all three* epochs, not
just one.

## 1. MPCORB — all designated objects (complete)

- File: MPCORB.DAT.gz dated 2026-12-14, 1,599,614 designated objects
  (parser's a/n consistency check passes for 1,599,178; 8,236 objects have
  a > 30 au). Propagator verified against the known 2015-07-22 positions of
  Pluto, Ceres, Eris, Haumea, Makemake, and Sedna.
- Method: two-body propagation of every object to the three anchor epochs;
  keep objects within 2° at all three (stage B); refine survivors with the
  full n-body model against all 21 fit positions (stage C).
- **Result: no match.** 10 stage-B survivors, all TNOs (a ≈ 42–78 au);
  stage-C maximum separations over the 21 fit positions run 4,199–8,485″.
  Closest single-epoch approaches among a > 30 au objects: 874″
  (2016 RC112, 2012 epoch), 525″ (2015 NS61, 2015), 213″ (2013 RG158,
  2019) — each degrees away at the other epochs.
- Closest approach by *any* designated object: (100126) 1993 QK7 at 14.0″
  at the 2019 epoch. It is a main-belt asteroid (a = 2.653 au, e = 0.154)
  that sits 40.9° away at the 2015 epoch and 125.6° away at the 2012
  epoch — a chance single-epoch conjunction, explicitly not a match.
- **No designated object in the 2026-12-14 MPCORB is Subaru 34.**

## 2. OSSOS VII (Bannister et al. 2018, ApJS 236:18) — complete

- Data: the CDS-format Table 3 files from the paper's own supplementary
  materials (arXiv:1805.11740 source): Ensemble.CDS (1,148 objects) +
  Uncharacterized.CDS (109) = **1,257 objects**, propagated from the
  catalog's own J2000 barycentric elements (a, e, i, Ω, ω, tperi),
  barycentric frame, light-time iterated (`ossos_xmatch.py`).
- Propagation check against each object's tabulated discovery position:
  median offset 120″, 90th percentile 285″, max 424″ — the expected
  two-body vs n-body-fit drift over the decades between perihelion and
  discovery. This sets the cross-match's effective resolution.
- **Result: no match.** Closest approach at any anchor epoch: 12,058″
  (3.35°; o5s04, a Centaur with a = 20.9 au, at the 2012 epoch) — 28× the
  worst propagation offset. Zero objects within 2° at all three epochs.
  Even inflating the match radius to 10× the worst validation offset
  (71′), nothing comes within it at any epoch.

## 3. DES Y6 (Bernardinelli et al. 2022, ApJS 258:41) — covered via MPCORB; file itself not retrievable here

- The catalog file could not be retrieved from this environment despite
  multiple routes: VizieR's web service and three mirrors (CFA timed out;
  NAOJ, CADC, and China-VO proxy-blocked; CDS proper 404), the CDS TAP
  service (empty/timeout), the CDS FTP tree ("page unavailable"), the
  journal's machine-readable-table URLs (404), and the arXiv source (no
  data files included). Recorded as an access limit, not a negative.
- Coverage argument: DES Table 3's first column is the MPC designation —
  all 814 DES objects are designated, so every one of them was propagated
  individually in the MPCORB sweep above, using the MPC's current fits to
  the same astrometry. No separate DES element set was re-propagated.
- Detectability: DES Y6's 50% completeness for the full fake population is
  r₅₀ = 23.77 mag (their Table 2). The candidate is r ≈ 24.6 — about
  0.8 mag below that — so DES would not be expected to have catalogued it
  even where its footprint overlaps the candidate's path.

## 4. Pan-STARRS lists — covered via MPCORB, with one scoped exception that cannot apply

- Weryk et al. 2016 (154 Centaurs, 255 classical, 121 resonant, 89
  scattered, 10 comets) and Holman et al. 2018 report MPC-designated
  objects; all were covered by the MPCORB sweep.
- Holman et al. 2025 (PSJ 6:152; arXiv:2506.02144): 692 objects, of which
  109 were not yet in the MPC database — the one published PS1 subset the
  MPCORB sweep cannot cover. It cannot contain Subaru 34 on two
  independent grounds stated in the paper itself: the search "did not
  explicitly search for objects closer than 80 au" (the candidate is at
  ~42 au), and PS1's depth (~22.5 mag) is roughly 2 mag brighter than the
  candidate (r ≈ 24.6). Pan-STARRS tracklets that do sit in the ITF
  (observatory F51) were swept in Search 1; all were fast-moving field
  objects.

## 5. WAMO status of the four tracklets (queried 2026-12-14)

MPC Where-Are-My-Observations API, request body per METHODS.md
(`["H495293 T09", "H430117 T09", "H495294 T09", "H489648 T09"]`).
All 14 observations are reported as "has been placed in the Isolated
Tracklet File (ITF)" — no designation, no identification with any
designated object. The 2026-12-13 status preserved in `data/subaru.json`
is unchanged as of 2026-12-14. Raw output: `wamo_2026-12-14.txt`.

## Conclusion

In the scopes actually searched — all 1,599,614 designated objects in the
2026-12-14 MPCORB, and all 1,257 objects in the OSSOS VII catalog's own
published elements — **Subaru 34 matches nothing**. The DES Y6 catalog is
covered object-by-object through its MPC designations (its own file was
not retrievable here), and the only published Pan-STARRS subset outside
the MPC database is excluded by that search's own distance and depth
limits. These are scoped negatives, not proof of non-existence: they say
the candidate carries no designation in the catalogs named, as of
2026-12-14.

Files: `mpcorb_xmatch.py`, `mpcorb_stageB.csv`, `mpcorb_stageC.csv`,
`mpcorb_stats.log`, `ossos_xmatch.py`, `ossos_seps.npz`,
`wamo_2026-12-14.txt`.
