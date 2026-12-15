"""Illustrate the omitted night in relative sky coordinates."""

from pathlib import Path
import sys, json, csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent
with (Path(sys.argv[1]) / "data/positions.csv").open() as f:
    rows = [r for r in csv.DictReader(f) if r["id"].startswith("H489648-")]
P = json.loads((here / "precision.json").read_text())
sky = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in rows])
obs = (sky - sky[0]) * 3600 * [np.cos(np.deg2rad(sky[0, 1])), 1]
preds = (
    np.array([[P[str(i)][r["id"]]["offset"] for r in rows] for i in [3, 0, 1, 2]]) + obs
)
navy = "#142d42"
muted = "#466479"
gray = "#dae2e7"
teal = "#027f7f"
red = "#b34716"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "text.color": navy,
        "axes.labelcolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "font.size": 11,
    }
)
fig = plt.figure(figsize=(11, 6.3), facecolor="#fafbf9")
fig.text(
    0.055,
    0.93,
    "SUBARU 34    /    7 SEPTEMBER 2016    /    ORBIT CHECK",
    color=teal,
    weight="bold",
    size=10,
)
fig.text(
    0.055, 0.848, "Can the orbit predict the missing night?", size=24, weight="bold"
)
fig.text(
    0.055,
    0.78,
    "I left both 2016 measurements out, then fit the orbit using July 2015 and three nights in Chile.",
    size=12,
)
ax = fig.add_axes([0.082, 0.286, 0.492, 0.385])
ax.set_aspect("equal")
ax.set_xlim(0.54, -3.22)
ax.set_ylim(-1.38, 0.27)
ax.set_xticks([0, -1, -2, -3])
ax.set_yticks([0, -0.5, -1])
ax.set_xlabel("East offset (arcseconds)")
ax.set_ylabel("North offset (arcseconds)")
ax.set_axisbelow(True)
ax.grid(color=gray, linewidth=0.65)
for s in ax.spines.values():
    s.set_visible(False)
ax.plot(*preds[0].T, color=teal, lw=1.4, ls="--")
ax.scatter(*preds[0].T, s=165, facecolors="none", edgecolors=teal, lw=1.7, zorder=3)
ax.scatter(*obs.T, s=28, c=red, zorder=4)
ax.text(-0.06, -0.34, "08:41 UTC", fontsize=10)
ax.text(-2.22, -0.92, "09:40 UTC", fontsize=10)
ax.legend(
    handles=[
        Line2D(
            [], [], marker="o", ls="", mfc="none", mec=teal, ms=10, label="Prediction"
        ),
        Line2D([], [], marker="o", ls="", color=red, ms=6, label="Measurement"),
    ],
    loc="lower left",
    frameon=False,
    ncol=2,
    fontsize=9,
    handletextpad=0.1,
    columnspacing=1,
)
fig.text(0.628, 0.681, "How far did the prediction miss?", size=12, weight="bold")
fig.text(0.628, 0.62, "Chilean nights used", size=10, color=muted)
fig.text(0.89, 0.62, "RMS error", ha="right", size=10, color=muted)
errors = np.sqrt(np.mean(np.sum((preds - obs) ** 2, axis=2), axis=1))
for i, (label, x) in enumerate(
    zip(["2017, 2018, 2019", "2018, 2019", "2017, 2019", "2017, 2018"], errors)
):
    y = 0.554 - i * 0.082
    fig.text(0.628, y, label, size=11)
    fig.text(
        0.89,
        y,
        f"{x:.3f}″",
        ha="right",
        size=11,
        weight="bold",
        color=teal if i == 0 else navy,
    )
    fig.add_artist(
        Line2D(
            [0.628, 0.628 + x * 0.48],
            [y - 0.017] * 2,
            transform=fig.transFigure,
            lw=3,
            color=teal if i == 0 else "#92acbd",
        )
    )
fig.text(
    0.628,
    0.21,
    "Each row also uses all 12 July 2015 positions.\nRMS combines the two misses into one typical error.",
    size=9,
    color=muted,
    linespacing=1.45,
)
fig.add_artist(
    Line2D([0.055, 0.947], [0.158, 0.158], transform=fig.transFigure, color=gray, lw=1)
)
fig.text(
    0.055,
    0.097,
    "The search for the Chilean images used clues from 2016. This tests consistency within the existing evidence.",
    size=10.5,
)
fig.text(
    0.055,
    0.045,
    "Source  ·  COIAS Subaru measurements and Blanco/DECam positions   /   Offsets from the first observation   /   Marker sizes illustrative",
    size=8.8,
    color=muted,
)
fig.savefig(here / "missing-night.png", dpi=170)
