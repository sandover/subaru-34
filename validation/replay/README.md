# Can the search manufacture an orbit?

**Two scrambled catalogs produced four-night links. Neither fit as closely as Subaru 34.** Each trial let the search choose its best result anywhere in the catalog. The comparison ends at the fourth catalog night, before any search in telescope images.

| Result | Unchanged catalog | 20–80″ shifts | 90–240″ shifts |
|---|---:|---:|---:|
| Catalogs searched | 1 | 256 | 256 |
| Three-night combinations passing the first screen, summed | 128 | 10,903 | 3,285 |
| Of those, spanning multiple report IDs | 55 | 7,686 | 3,178 |
| Of those, within 1″ joint RMS | 15 | 77 | 33 |
| Catalogs with at least one passing middle-night prediction | 1 | 3 | 0 |
| Catalogs with any accepted fourth night | 1 | 2 | 0 |
| Catalogs with a fourth-night score ≤ Subaru 34’s | 1 | 0 | 0 |

For each possible return, refit the orbit and measure the typical angular miss (root mean square, RMS) separately on the starting three nights and the return night. Take the larger error. Lower is better.

| Catalog | Accepted returns for this starting triple | Starting RMS | Return RMS | Best score |
|---|---:|---:|---:|---:|
| Original Subaru 34 | 13 | 0.1362″ | 0.0743″ | 0.1362″ |
| Small shift 8 | 21 | 0.3589″ | 0.3490″ | 0.3589″ |
| Small shift 93 | 0 | — | — | — |
| Small shift 233 | 33 | 0.3634″ | 0.3357″ | 0.3634″ |

The original four surviving triples yielded 27, 13, 2 and 3 accepted returns. Multiple returns can fit the same short arc. The 2016 pair H489648 gave the lowest score across all four searches. The return measurements entered the refit. The score measures agreement after fitting, not the accuracy of a blind forecast.

## Interpretation

With zero equally precise links in 256 draws, the one-sided 95% upper limit is **1.16% per catalog under each shift model** (`1 − 0.05^(1/256)`). Small shifts gave a looser four-night match in 2/256 draws. The two shift ranges have different background rates, so I report them separately.

This tests the possibility of a coincidence across scrambled nights. It cannot assign odds to Subaru 34. In particular, a real three-night orbit paired with an unrelated fourth night is a different problem. Only three scrambled triples reached the return search. The shifts can displace groups across survey edges and leave some correlations intact. The comparison fixes the measured groups, original search rules and the score chosen after seeing the object. It omits earlier choices of searches and the [subsequent archive searches](../../chain-test/README.md). An independent observing night would test the proposed orbit.

## Procedure

- [Plan](plan.md) · [Original search](observed.json) · [512 trials](catalogs.jsonl) · [Every return search](returns.jsonl) · [Separate four-group experiment](../search3_false_positive_summary.md)
- Start with 49,097 slow groups from the [MPC Isolated Tracklet File](https://minorplanetcenter.net/iau/ITF/itf.txt.gz). Apply a common east/north offset to each observatory and night, indexed by floor(MJD − 0.5). Draw directions uniformly and radii uniformly in area. Keep measured rates and times fixed. A translated field preserves local clustering approximately.
- Recompute speed eligibility, endpoint pairs within 4.5° separated by 2–45 days, distances from 24 to 200 au and three radial speeds. Keep rate-compatible middle groups within 42″. The counts array lists sky/time pairs, distance and speed trials, compatible pairs, compatible templates and middle predictions in order.
- Fit across report IDs. Require ≤1″ joint RMS and ≤0.75″ RMS on the middle night using an endpoint-only orbit. The first screen already used the middle night. The unchanged search recovered all four original triples. The compiled screen also matched the original Python screen counts on all three scrambled catalogs with survivors.
- For each survivor, profile the allowed distances, generate bound orbit families and search the shifted raw file over MJD 55927–61405 beyond 45 days. Regroup by local noon for returns, including pairs at least ten minutes apart. The shift key stays the same as in the initial search. For each group near the orbit grid, try up to three starting orbits, stopping at the first accepted fit. Require starting RMS ≤2″ and return RMS ≤1″. Compare the best score anywhere with the unrounded 0.13623226032894292″ benchmark. These are search results under a finite grid and local optimization.

## Reproducibility

From this directory, run `python check.py` with the [pinned dependencies](../../requirements.txt) to recount all tables, check that every survivor received follow-up and calculate exact binomial bounds. This uses saved results.

An exact rerun requires the original **11 December 2026 snapshot** and [MPC observatory codes](https://minorplanetcenter.net/iau/lists/ObsCodes.html). The live files change. The snapshots are not redistributed. The runs used the existing extracted groups with the source hash below and read the compressed file anew for each return search. Python 3.13 and a C++17 compiler were used.

| File | SHA-256 |
|---|---|
| Compressed ITF, 8,952,834 rows | `d45c020780f4dc6cd05d3f06a5ea70ddfb01b8bb82241ee79e7041a0772d4992` |
| Observatory codes | `402874f0d9b7359fbeeff7e12b3a7198420d3685df27b00e984b2f9c52dfefbb` |
| Extracted groups used here | `7832ad51ecaf07e72f85dbe25d20f7e51efe1e17313b6ad363769e0fe40a69e3` |

Set ITF and CODES to absolute paths. Output goes to a new temporary directory. The commands run serially. The published runs divided the same draw indices among ten processes. Index zero is unshifted. Indices 1–256 and 257–512 select the two bands respectively.

```sh
work=$(mktemp -d)
python tracklets.py "$ITF" "$work/tracks.json"
python prepare.py "$work/tracks.json" "$CODES" "$work/geo.npz"
c++ -std=c++17 -O3 -shared -fPIC screen.cpp -o "$work/screen.so"
python catalog.py "$work/tracks.json" "$work/geo.npz" "$work/screen.so" 0 513 > "$work/all.jsonl"
python - "$work/all.jsonl" <<'PY' > "$work/indices"
import sys,json
for i,line in enumerate(open(sys.argv[1])):
    if json.loads(line)['passed']:
        print(i)
PY
while read -r i
do
  python returns.py "$ITF" "$work/tracks.json" "$CODES" "$work/all.jsonl" "$work/return-$i.json" "$i"
done < "$work/indices"
```

The row indices refer to the sorted extracted groups. Floating-point details can affect the optimizer. Recheck the unshifted benchmark before interpreting results on another platform.
