# Repeating the checks

In the repository root use Python 3.13 and [the base dependencies](../requirements.txt). Work on a disposable copy. Regeneration rewrites derived tables.

Run `python conditional/check.py` to check the saved experiments offline. Run `python conditional/summary.py fourth corridors` to rebuild the count tables from the 1,024 saved shift trials and two monthly peak lists. These commands audit the counts. They do not regenerate the shifted fits or the September and November detector searches. The [design](plan.md) documents selection, draws and follow-up tests. The fourth-night trials use a fixed set of 300 prefiltered candidate groups across four starting arcs, seed 341216 with a separate random stream for each band and draw, uniform angle and uniform radius per station-night. For comparison, the [complete catalog replay](../validation/replay/README.md) varies the starting nights too and draws uniformly in area.

For the new exposure-order test, retrieve the ten [2019 detector files](../blanco-2019/inputs.json) via their URLs, preserving filenames. Run `python conditional/order.py IMAGE_DIRECTORY --verify`. It verifies each SHA-256 digest. Omit the switch to regenerate [the score matrices](order.json). Columns follow prediction time with one extra stationary column. Rows follow exposure order.

For the fits and image scores set D to the absolute path of this directory, S to the repository root, I to the [compressed catalog snapshot](../validation/replay/README.md), and IM1 through IM3 to the directories containing the 24 hashed detectors in [the image manifest](../chain-test/inputs.json). Repeat a directory if needed. The [thirteen return candidates](shortlist.json) come from the unshifted return search for the July 2015 triple. The image tests use the earlier 2012 registration and the C1–C4 centers, separate from the four remeasured T14 positions.

```sh
python "$D/holdout.py" "$S"
for i in 0 1 2 3
do
  python "$D/jackknife.py" "$S" "$i"
done
python "$D/precision.py" "$S"
python "$D/figure.py" "$S"
python "$D/night.py" "$I" "$S"
gzip -dc "$I" | LC_ALL=C grep -E '2016 09 07\.(36229|40325).*T09$' > "$D/same.txt"
python "$D/same_frames.py" "$D/same.txt"
python "$D/images.py" "$S" "$IM1" "$IM2" "$IM3"
python "$D/images.py" "$S" "$IM1" "$IM2" "$IM3" --wide
for variant in all available selected
do
  python "$D/score.py" "$variant"
done
python "$D/centering.py" "$S"
python "$D/held_images.py" "$S" "$IM1" "$IM2" "$IM3"
python "$D/marginal.py" "$S" "$IM1" "$IM2" "$IM3"
```

The inclusion masks and subsequent diagnostics are described in the [plan](plan.md). The image maps are saved so the three score variants can also be recomputed without downloading the detectors. The fits and image scores share the original selection. These are diagnostics of one candidate.
