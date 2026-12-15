# Random four-night sets

**Use the [whole-catalog replay](replay/README.md) to assess selection.** This smaller experiment asks whether four Subaru groups drawn at random near the observed pattern can fit a bound orbit at 35–50 au. The candidate passes. None of 600 fresh random sets passed the preliminary 2″ screen. A search that chooses among millions of combinations can still find rare coincidences.

## Correction and replacement

The [first 100](fp_mc_pilot.jsonl) and [next 500](fp_mc_results.jsonl) historical draws contain **22** in-band screen results, with median maximum residual 595.16″. The original report said 21. Its 60,241,174 figure counted slot products before rejecting same-night combinations. Filtering one slot after choosing its partner biased the sample, and overlapping slots could count a set twice. The old screen also used an incorrect Stumpff S function for negative arguments during unbound iterations. Those trials are retained for audit only. Discard the original tail extrapolation and the factor-of-840 comparison.

The replacement uses the December 11 discovery snapshot, not the later snapshot of the historical pilot. The [counts](fp_counts.txt) give 225,418 groups of observations with an H identifier at T09, grouped by identifier and UTC date. For each anchor the other three windows are centered at +6.97, +7.98 and +419.78 days with a tolerance of two days and a sky radius of 0.30° around the [specified offsets](fp_prep.py).

1. Weight each anchor by the product of its three window sizes. Draw independently and uniformly inside each window. The factors cancel, so each ordered proposal has equal probability.
2. Reject the whole proposal if two nights coincide. If both early groups can exchange slots, retain only their chronological assignment. The anchor and final window cannot overlap any other window. This leaves one proposal per valid set.
3. Exclude the actual four groups. This leaves 39,533,450 possible sets. Draw with replacement. The [600 recorded sets](fp_uniform.jsonl) happened to be distinct.

The two-body fitter tries eight line-of-sight speeds. The best bound in-band fit must miss by at most 2″ at every measurement to advance. The final check refits up to three starts with planetary forces and requires a converged bound solution in the same band within 0.203″. The [candidate calibration](fp_calibration.json) reached 0.197″. This short-arc fit serves only to check the procedure. It is not the reference orbit.

Of 600 new draws, 41 had a bound in-band screen result. Their maximum residuals range from 23.47″ to 961.13″, median 565.75″. None advanced. A finite grid and local optimizer can miss solutions. Zero successes gives a one-sided 95% upper limit of 0.498% per random set under this procedure. It cannot establish the probability of a false discovery.

## Repeat

From this directory use the compressed MPC file described in [the catalog replay](replay/README.md). Set ITF to its absolute path. The optional compiled propagator checks both signs of orbital energy against the Python implementation. Numerical optimizers can take different paths across platforms. The records include wall times that vary by machine.

```sh
work=$(mktemp -d)
gzip -dc "$ITF" | LC_ALL=C grep 'T09$' > "$work/t09.txt"
python - "$work" <<'PY'
from pathlib import Path
import sys, numpy as np, itf_pipeline as it
p=Path(sys.argv[1])
o=it.parse_itf(p/'t09.txt')
it.validate_parser(o)
np.savez(p/'itf_obs.npz', **o)
PY
script="$PWD/fp_prep.py"
(cd "$work" && python "$script")
c++ -std=c++17 -O3 -shared -fPIC kepler.cpp -o "$work/kepler.so"
python check_dynamics.py "$work/kepler.so"
python fp_mc.py --pool "$work" --native "$work/kepler.so" --calibrate
for k in 0 1 2 3 4 5 6 7 8 9
do
  python fp_mc.py --pool "$work" --native "$work/kepler.so" --seed $((3412150+k)) --trials 60 --out "$work/$k.jsonl"
done
python audit_sample.py "$work"
```

The audit reconstructs the random draws and checks each saved identifier, UTC night and measurement count. Run `python replay/check.py` to recount the published results without the snapshot.
