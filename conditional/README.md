# Subaru 34 · Could the fourth night belong to someone else?

**Keep searching for a blind recovery.** The orbit predicts two measured positions remarkably well. Our earlier knowledge of those positions influenced where we looked in the other images. These tests measure how much that matters. They add no observations.

## Hide September 7, 2016

Fit an orbit using 12 positions from three Subaru nights in July 2015 and one position in each of 2017, 2018 and 2019 from Chile. Leave 2012, 2016 and 2021 out of the calculation, including the starting guess. The two withheld Subaru positions miss by **0.030″ and 0.130″**, or 0.094″ root mean square (RMS). A second initialization agrees. With any one Chilean year also omitted the 2016 RMS ranges from 0.31″ to 0.54″.

![The two withheld positions compared with the prediction](missing-night.png)

Of [151 catalog identifiers](same-frames.json) measured at both Subaru timestamps, the nearest alternative misses by 289″ RMS. One other pair, H374291, moves even closer to the predicted speed and direction but lies about 17 arcminutes away. This comparison covers only the unlinked records at those timestamps. [Orbit fit](holdout.json) · [Omissions](precision.json) · [Nearby timestamps](night.json). The latter are leads only. Detector coverage remains unverified.

**How much help did we get by knowing where to look?** Repeat the image search in 940 nearby patches, choosing the strongest peak each year within ±1.2″ per coordinate. Undo each patch's translation, combine the three peaks with July 2015 and predict 2016. On this grid the target recovers the same dates and gives 0.090″ RMS. Eight other patches do as well, or eleven using 0.0943″. None matches the three individual image scores together. The [calculation](centering.json) uses a linear approximation checked against a nonlinear fit at the target. Some patches have fewer available dates.

## Keep three nights and move the possible returns

Keep the three starting nights fixed for each of four candidate orbits. Shift the possible returns together by observatory and night, then refit. Score each fit by the larger of the starting and return RMS errors. Count a trial once if any orbit scores at most 0.136232″, the measured benchmark.

| Shift radius | All groups | Exclude the 2016 pair | Exclude pair, allow 10% more error |
|---|---:|---:|---:|
| 30–120″ | 24/512 | 0/512 | 0/512 |
| 180–420″ | 3/512 | 0/512 | 7/512 |

Every strict match reused H489648, the pair under test. Every relaxed match after exclusion used H374291. Its best shifted fit scores 0.137681″, just 1.1% worse. A fit can absorb a substantial position error by adjusting the orbit. Removing the pair also removes its unusual motion from the background, which matters if the pair itself is unrelated.

For each band separately, zero in 512 gives a one-sided 95% binomial upper bound of 0.584% on the match rate **under that shift model with H489648 removed**. This assumes independent random displacements of a fixed, prefiltered set of 300 entries across four families. It omits possible entrants outside those windows and does not repeat discovery. [Counts and sensitivity](fourth-summary.json) · [Trial records](draws.jsonl.gz).

## Can the photographs fool us?

**2021.** Search 120 displaced tracks in September and November using the full motion grid. Remeasure all 218 peaks including the original search on calibrated detectors after subtracting a template from the opposite month. Require 90% of the original sampling. [Nine of 111](corridor-summary.json) September controls and **32 of 120** November controls match the candidate's signal. Six of 111 match both. November alone is weak evidence.

Those six yield eight pairs. Undo the displacements and fit each pair together with the original Subaru positions. All fits converged. Only the [actual pair](pair-0-2374-2370.json) passes the existing cuts for a bound orbit, Subaru RMS ≤0.18″ and maximum 2021 miss ≤0.60″. Its largest 2021 miss is **0.145″**. The [closest control](pair-119-2426-3022.json) misses by 11.89″. The windows overlap. All eight pairs reuse a November feature about 205″ away, six involve a bright stationary core and two come within 0.7″ of the September target.

**2012 and 2017–19.** Compare the weakest year along each track on 24 images using the older Subaru-plus-2021 prediction. The result depends heavily on how much the prediction can move. Each entry counts nearby tracks at least as strong as the target.

| Image coverage | Exact prediction | Allow correlated orbit errors |
|---|---:|---:|
| [Every date, narrow east–west strip](pixel-all.json) | 26/88 | 0/88 |
| [At least one date each year](pixel-available.json) | 317/940 | 0/940 |
| [Only the four previously chosen dates](pixel-selected.json) | 262/786 | 0/786 |

Allowing physically linked offsets gives each patch the same 659 possible paths (503 distinct paths on the four selected dates). At the exact prediction, dropping 2012 gives 0/940 matches. The results share pixels and previous choices.

**A harder test gives mixed results.** Predict each Chilean year from July 2015 and the other two Chilean years, and 2012 from all three plus July 2015. At those [exact predictions](held-scores.json) 710/940 controls match or beat the weakest year. The 2012 signal ranks first but 2019 ranks 878th of 941. Its 2.59″ miss lies within the 3.80″ long axis of the forecast uncertainty. On the four chosen dates with complete coverage of the sampled uncertainty regions, [averaging over the predicted uncertainty](ellipse.json) gives 147/717 matches versus 528/717 at the exact centers.

## Does the 2019 sequence favor the actual time order?

I applied an alternative measurement to the original detector pixels. Use each header’s sky solution directly, without the Gaia adjustment or fitting a peak. At each forecast use Gaussian weights of width 1.8 pixels, subtract the median in a 9–15 pixel annulus and divide by the annular robust scatter times the weight norm. Sum these scores across exposures. Repeat with all permutations of the predicted positions and with a single stationary point at their mean.

| Object | Actual order | Reverse | Stationary | Orders at least as strong |
|---|---:|---:|---:|---:|
| Known 2013 RG158 | 30.06 | 13.65 | 20.76 | 1/24 |
| Subaru 34 | 22.23 | 2.65 | 12.44 | 1/720 |

The actual order also ranks first when dropping any single exposure from either sequence. These [scores](order.json) reuse the [previously selected images and predictions](../blanco-2019/README.md). Nearby positions overlap, and a stationary point at the mean need not be the strongest stationary alternative. The counts describe a retrospective ordering test. They give no discovery probability and supply no new astrometry.

## Decision

These tests reuse data and selection decisions. Do not multiply their rates or quote a probability that the candidate is false. Before inspecting fresh images, record the predicted locations, error regions, quality criteria and a rule for counting hits and misses. Apply the same rule to nearby controls. Prioritize the five July Rubin visits.

[Design and later diagnostics](plan.md) · [Regeneration](repeat.md) · Run `python check.py` with NumPy for offline consistency checks. Use `python summary.py fourth corridors` with SciPy to rebuild the count tables first.
