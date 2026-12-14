This repository holds the evidence for one proposed orbit linkage. Start with [the timeline](cfht/TIMELINE.md) and [positions](data/positions.csv). When a claim changes, update its evidence and the README together, and keep earlier releases intact.

Check the proposed link against prior reports. Keep the 2012 CFHT test separate from the reference fit. A filing changes the reporting status. Count a new night only when the images support it.

For orbit changes, run `python orbit.py` here and compare the four maxima with [the reference](results/orbit.json). This checks the fit from positions. Image claims need their own measurement checks.

If the sibling roman-discovery checkout exists, review its Subaru 34 record before changing a conclusion. Sync both timelines and run `python3 analysis/subaru34-followup/check_shared.py` there. Read both summaries for agreement. Flag any check you could not run.

Write for astronomers who want to challenge the link. Credit the observers, explain the strongest alternative and give a test that could distinguish it. Keep private correspondence out of public files. Get Brandon’s approval before publishing, submitting or contacting anyone.
