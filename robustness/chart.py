"""Plot the largest prediction miss each night, with positions grouped by UTC date."""

import csv
import json
from pathlib import Path

here = Path(__file__).resolve().parent
data = json.loads((here / "results.json").read_text())
with (here.parent / "data/positions.csv").open() as f:
    dates = {r["id"]: r["utc"][:10] for r in csv.DictReader(f)}

svg = [
    """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 740 592" role="img">
<title>One orbit per group, then a check against the other six nights</title>
<rect width="740" height="592" fill="#f7f6f2"/>
<g font-family="sans-serif" fill="#182a36">
<text x="24" y="36" font-size="23" font-weight="bold">Two-group split: largest miss per night</text>
<text x="24" y="64" font-size="15">Each bar is the largest residual on one night, predicted by the other group (″).</text>"""
]
for i in range(5):
    x = 170 + 110 * i
    svg.append(f'<path d="M{x} 106V540" stroke="#c9cdcf" />')
    svg.append(f'<text x="{x}" y="98" text-anchor="middle">{i / 4:g}″</text>')
for k, (group, color, title) in enumerate(
    [
        (
            "A",
            "#156763",
            "Subaru, CFHT and 2019 Blanco predict the other Blanco nights",
        ),
        (
            "B",
            "#874320",
            "The six other Blanco nights predict Subaru, CFHT and 2019 Blanco",
        ),
    ]
):
    y = 130 + 219 * k
    svg.append(f'<rect x="15" y="{y - 21}" width="700" height="31" fill="#f7f6f2"/>')
    svg.append(f'<text x="24" y="{y}" font-weight="bold" fill="{color}">{title}</text>')
    misses = {}
    for name, row in data[group]["omitted"].items():
        date = dates[name]
        misses[date] = max(misses.get(date, 0), row["separation_arcsec"])
    for date, d in sorted(misses.items()):
        y += 29
        svg.append(f'<text x="24" y="{y + 5}">{date}</text>')
        svg.append(
            f'<path d="M170 {y}h{440 * d:.2f}" stroke="{color}" stroke-width="12"/>'
        )
        svg.append(f'<text x="{180 + 440 * d:.2f}" y="{y + 5}">{d:.3f}″</text>')
svg.append("""<text x="24" y="573" font-size="14">Both groups share the original search's selection, so this tests internal consistency only.</text>
</g></svg>""")
(here / "misses.svg").write_text("\n".join(svg) + "\n")
