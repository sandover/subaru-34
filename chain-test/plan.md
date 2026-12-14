# Can unrelated sky patches imitate the multi-year follow-up?

Freeze before scoring. Treat the original Subaru search and the 2021 selection as given. Reuse the earlier sky forecasts, never the peak coordinates. Replay the subsequent follow-up on real images from 2019, 2017–18 and 2012. We already know which nights looked good.

1. In 2019 and 2012 difference early and late flux at both ends of each predicted movement. Use the weaker endpoint so a bright stationary star cannot win by itself. Allow the best of three saved forecasts per year. In 2017 and 2018 choose the best available night in each year, summing clipped filter scores. Apply the same rules to every comparison field.
2. Search a common offset within 1.2″ per coordinate at 0.3″ pitch within each night. Use a six-arcsecond grid of nearby comparison centers extending 120″ per coordinate, excluding radii below 12″. Require full detector coverage for every option in each year. Record the best score for each center. Also report zero-offset results and winning dates.
3. Run 10,000 random mismatches of the four years using seed 34014. Rank each year's maximum against the local controls, including one extra count for the candidate. Score the chain by its weakest year (largest upper-tail fraction). Report the exact product of the empirical fractions under independent sampling with replacement. Also compare coherent translations that keep the same offset across years. Drop one year at a time. Report individual years even if the joint test fails.
4. As positive controls, add ideal Gaussian point responses to the real background at the primary predictions at two strengths. Check both rank and recovery of the planted location. These are filtered signal tests, not full detector simulations.

The experiment tests the follow-up conditional on the earlier search. We cannot reconstruct every choice, the number of starting objects tried, or the rate at which unrelated Subaru groups survive selection. No outcome measures discovery probability. A common false chain or frequent missed plants would argue for caution.

## Additional check after the first replay

The forecasts in the first replay include earlier follow-up choices. Repeat with just the historical trajectory from Subaru and the 2021 peaks. Keep all nights and both scoring modes. Compare the new ranks even if the single trajectory misses.
