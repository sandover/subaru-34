# Where Subaru could have caught the object in 2014

**Start with September 22.** The Canadian Astronomy Data Centre (CADC) lists all six long exposures at the predicted positions that night. On October 1 only five of eight long exposures survive the same check. Across three nights, 14 long exposures and five short ones remain worth checking. We have no 2014 Subaru pixels or new sightings.

## What changed on December 14, 2026

The earlier search allowed 180 arcseconds of extra sky around the path. We queried the [CADC fixed-position index](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/documentation.html) at the exact prediction for each image without that margin. A nearby [control position](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/fixedssos.pl?pos=350.48458%2C-1.415318&extres=no&xyres=no&format=tsv) returns all 22 archive IDs with target name `SSP-Deep-DEEP2-3`. That identifies the survey and field. Subaru's Strategic Program Deep archive is the place to look.

| UTC night | Long visits at their predicted positions | Predicted shift from first to last |
|---|---|---:|
| September 18 | y 6428, 6436, 6444 | 2.05″ |
| September 22 | r 7186, 7194, 7202 and i 7254, 7262, 7270 | 8.87″ |
| October 1 | z 9646, 9654, 9670, 9678 and g 9810 | 15.82″ |

The letters indicate filters. A visit means one camera exposure. We count 180 and 270 seconds as long. Each filter also has one 30-second visit. The table excludes those shorter images. An arcsecond (″) spans 1/3,600 of a degree.

**October depends heavily on a single green image.** The index omits 9662, 9818 and 9826 at their own predictions. The original 17.14″ span included 9826. The four remaining z exposures cover only 3.83″ without the later green exposure. Moving the query 10″ east brings 9818 back into the index. All three missing visits return at a nearby control position. Small changes in telescope aim matter near a field edge.

The index returns −9999 for detector number and pixel coordinates. It cannot tell us whether a working detector covered the target or whether Subaru includes each visit in its processed release. We need the images and masks to settle this. An image missing from the index tells us nothing about the object's brightness.

## Check the archive and retrieve individual images

1. Use [Subaru's data access page](https://hsc-release.mtk.nao.ac.jp/doc/index.php/data-access__pdr3/). On December 14 the [registration form](https://hsc-release.mtk.nao.ac.jp/datasearch/new_user/new) offered Amateur and Astronomical Research. The [Deep + UltraDeep directory](https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr3_dud/) and individual image service both require sign-in.
2. In [Catalog Archive Server](https://hsc-release.mtk.nao.ac.jp/datasearch/), select PDR3 and run [frames.sql](frames.sql). Check timestamps and filters against [the predictions](predictions.csv). The [frame table](https://hsc-release.mtk.nao.ac.jp/schema/schemata/pdr3.pdr3_dud.frame.json) gives a row per detector with four sky corners. The query checks all 22 visits, including the three uncertain ones. We verified column names against the live schema and tested the visit selection locally. We lack a live query result.
3. Obtain [Subaru's downloadCutout.py](https://hsc-gitlab.mtk.nao.ac.jp/ssp-software/data-access-tools/-/tree/master/pdr3/downloadCutout/) and run the command below in this folder. It requests one sky box per filter, including masks and noise estimates. The service can return other dates. Keep only the matching visits. Subaru calls each single exposure on a common sky grid a [warp](https://hsc-release.mtk.nao.ac.jp/doc/index.php/available-data__pdr3/). Combining many nights into one image can erase the moving dot.

```sh
python3 downloadCutout.py --list=cutouts.txt --type=warp --rerun=pdr3_dud \
  --sw=45arcsec --sh=45arcsec --image=true --mask=true --variance=true
```

We checked all five [requests](cutouts.txt) with Subaru's own file parser offline. This test checks input syntax only. Before viewing the target, verify timestamps, detector coverage and usable pixels. Set the search radius, detection threshold and comparison paths using local noise. Test September 22 first, compare the two filters separately and reserve October 1 for a prediction without further tuning.

## Repeat the camera check

From this directory run `python3 -B coverage.py` and `python3 -B boundary.py`. These read [the per-visit results](camera.json) and [control searches](boundary.json). Add `--refresh` to either command to repeat its public CADC queries with curl and replace its saved results. Each record includes its exact query URL. The coverage test also checks filter, integration time and midpoint against the forecast. The boundary test varies the October coordinates by 10″ along each axis and by 180″ along both axes.

The forecasts use the earlier orbit including the provisional 2021 measurements, before we added 2017 and 2018. We use the `all` coordinate columns. The shifts above use the difference in right ascension times the cosine of declination, combined with the declination change by Pythagoras. These shifts describe the expected motion only.
