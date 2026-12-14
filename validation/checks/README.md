# Would the search recognize a known object?

**The search can miss known objects.** I tested it on real observations whose identities the MPC already knew. A few days of measurements can pin down where an object appeared while leaving its orbit uncertain.

| Objects with comparable apparent motion | Tested | Within two degrees on three dates | Within 3 arcseconds at every measured position after refinement |
|---|---:|---:|---:|
| Observations span 5–9 years | 67 | 67 | 67 |
| Observations span 2–32 days | 170 | 169 | 168 |

I chose three nights near the start, middle and end of each object's observed span. I then checked the catalog's best orbit against the observations. The three-arcsecond threshold summarizes this experiment. It does not measure the probability of a prior identity for Subaru 34. [Full sample and selection](identity.json) · [Two failures checked again](forced-refinement.json)

## First comparison with original measurements

The [expanded test](expanded.md) now covers 2,008 names, including this sample.

The proposed path missed all **15,655 optical positions for 465 known objects** in this sample. The nearest came from 2015 NS61, 595 arcseconds away. The sample combines [440 controls](observations.json.gz) with [32 short histories](subaru-months.json) whose first or last measurement fell in July 2015 or September 2016. Seven names overlap. The latter group includes all entries in the [JPL snapshot](../../population/README.md) with those endpoints and a reported span of 30 days or less.

Run `python direct.py` here to recompute [the comparison](direct.json) from the saved [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/). The script uses optical C and B records between modified Julian dates 45000 and 61600. [A separate check](../../encounters/README.md) examines seven specific names, including other neighbors. The samples overlap.

## Could we link the right nights?

I removed the names from 1,552 nightly groups and mixed them with 49,097 isolated groups. Of the 440 controls, 114 had three nights close enough in time and sky position for the original search. It linked 109 correctly. Of those, 72 also passed a test that predicted the middle night from the outer two to within 0.75 arcseconds.

One mixed group passed that test too. Its isolated label resembles the known designation, and the published nights predict the isolated measurements to 0.36 arcseconds. The group could contain another sighting of the same object. I count it as unresolved. [Linking results](discovery.json) · [Additional fits](extra-nights.json)

These trials start with measured positions. They measure neither the chance of detecting a faint source in an image nor the probability that Subaru 34 is real. The tables preserve the trial results. The direct comparison script reproduces the position check only.
