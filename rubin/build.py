"""Embed the predictions so the notebook needs no local files on Rubin."""

import json
from pathlib import Path

cells = []


def cell(text, kind="code"):
    data = dict(cell_type=kind, metadata={}, source=text.strip().splitlines(True))
    if kind == "code":
        data.update(outputs=[], execution_count=None)
    cells.append(data)


cell(
    """# Does Subaru 34 return in July 2025?
Freeze this notebook before viewing pixels. Keep November sealed. Run the synthetic trial first. The later cells require Rubin Science Platform and calibrated visit images. Missing data means inconclusive.""",
    "markdown",
)
cell("visits = " + Path("predictions.json").read_text())
cell(Path("blind.py").read_text())
cell("""trial=challenge()
print(trial)
assert trial['blank']['passed']==0 and trial['23.89']['within_04_arcsec']>=200
assert score(np.full((5,73,73),np.nan)) is None
test_stamps={p:np.zeros((5,73,73)) for p in [*controls,(0,0)]}
assert evaluate(test_stamps)[0]=='no promotion'
test_stamps[0,0]=weights[:,None,None]*template/norm
assert evaluate(test_stamps)[0]=='inspect'
test_stamps[controls[0]]=test_stamps[0,0].copy()
assert evaluate(test_stamps)[0]=='no promotion'
for p in controls[:6]:test_stamps[p][:]=np.nan
assert evaluate(test_stamps)[0]=='inconclusive'""")
ns = {}
for entry in cells[1:]:
    exec("".join(entry["source"]), ns)
Path("trial.json").write_text(json.dumps(ns["trial"], indent=2) + "\n")
cell(
    """## Check all five detector footprints before requesting images
Stop if any visit has no unique detector or lacks pixels. Use the DP2 registry recipe from [Rubin tutorial 205.2](https://dp2.lsst.io/v/SP-3082/tutorials/notebook/205/notebook-205-2.html).""",
    "markdown",
)
cell(Path("rubin.py").read_text())
cell(
    """## Review rule
Only inspect a peak that scores at least 3 in both groups and 6 overall at one common offset, and beats every usable displaced track. A masked target or fewer than 19 usable controls leaves this test inconclusive. Check individual exposures, stationary sources and real-field injection sensitivity before interpreting a peak or blank. Reserve November for a separate prediction.""",
    "markdown",
)
cell("""stamps={p:np.stack([extract(im,v,p) for im,v in zip(images,visits[:5])]) for p in [*controls,(0,0)]}
decision, scores=evaluate(stamps)
print(decision, scores)""")
Path("July.ipynb").write_text(
    json.dumps(dict(nbformat=4, nbformat_minor=4, metadata={}, cells=cells), indent=1)
    + "\n"
)
