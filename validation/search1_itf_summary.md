# Validation Search 1 — Full MPC Isolated Tracklet File (ITF) sweep

Date: 2026-12-14. Research only; nothing submitted or posted anywhere.

## Question

Brandon's four Subaru tracklets came from COIAS's subset of the ITF. Does the
**full** ITF contain any *additional* tracklet — from any observatory — whose
positions and motion match the Subaru 34 orbit (first_21 fit) on nights not
already in `data/positions.csv`?

## Method

- ITF downloaded 2026-12-14 from
  https://minorplanetcenter.net/iau/ITF/itf.txt.gz — 129,200,162 bytes gz,
  723,585,879 bytes decompressed, 8,933,159 lines, all 80 columns.
- Orbit: first_21 state vector in `results/orbit.json`, propagated with the
  `orbit.py` force model (Sun + 8 planets + Moon, DOP853, light-time
  iteration) via `validation/ephemeris.py` (geocentric; topocentric parallax
  at 42 au is ≤0.21″). Ephemeris validated against all 25 published
  positions: predicted vs observed 0.03–0.49″; worst difference vs the
  published topocentric separations 0.152″.
- Parser validated exactly: it reproduces all 14 Subaru ITF positions with a
  worst coordinate difference of 0.0000″.
- Sweep: every ITF observation with parseable RA/Dec was compared against
  the ephemeris at its own epoch; hits within 900″ were grouped by tracklet
  and tested for position *and* rate consistency. Offset control fields
  (+2° RA, −2° Dec) were swept the same way to gauge background density.

## Scope actually searched

- **8,875,325 observations** (MJD 43850–61380) carried through the sweep.
- Excluded: 37,185 rows (0.42%) that do not encode RA/Dec — 37,184 carry the
  's' satellite/offset format (WISE/C51 dominates with 34,888; also 258,
  274, 249, 250) and 148 carry 'v' (roving observer). Those lines encode
  spacecraft geocentric offsets. They cannot contain this candidate in any
  case: WISE's limit is ~17 mag and Gaia's ~21 mag, vs the candidate's
  r ≈ 24.6.

## Results

- **Positive controls recovered cleanly.** The four known tracklets are the
  four tightest groups in the entire file, by a factor of ~250:
  H489648 max sep 0.17″, H495293 0.18″, H495294 0.19″, H430117 0.27″, with
  observed rates matching prediction (e.g. H489648: 2.929 vs 2.918 ″/hr).
- **Zero** non-known observations within 60″ of the prediction at their
  epoch; zero within 10″.
- The nearest non-known groups are ≥68″ away (H489651 68.2″, H430096 68.7″,
  H489652 76.3″, H365468 94.6″), and **every** non-known group under 300″
  (33 groups; 95 individual observations) moves at 5.4–45.7 ″/hr against
  the candidate's predicted 0.17–3.2 ″/hr — 5–30× too fast. These are
  main-belt / nearer field objects, not the candidate. All 7 multi-night
  non-known groups have max separations >559″ with inconsistent rates.
- Background: 977 coarse hits within 900″ vs 639 (+2° RA) and 281 (−2° Dec)
  in the offset controls (controls sit at different ecliptic latitudes, so
  they bound rather than exactly normalize the background).

## Conclusion

Within the fit arc the prediction uncertainty is ≲1″, so a genuine
additional tracklet would have appeared within a few arcseconds with a
matching rate. None did. **The ITF, in the scope searched (8,875,325
RA/Dec observations), contains no fifth tracklet for this orbit.** This is
a scoped negative — it covers the ITF as published on 2026-12-14 and the
RA/Dec observation set described above — not a claim about observations
never submitted to the MPC.

Files: `itf_pipeline.py`, `itf_hits.csv`, `itf_groups.csv`, `itf_obs.npz`,
`itf_pipeline.log`, `ephemeris.py`.
