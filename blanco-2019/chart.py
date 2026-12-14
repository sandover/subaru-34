"""Plot the independently selected peaks against the six earlier predictions."""

import json
from pathlib import Path

here = Path(__file__).resolve().parent
rows = json.loads((here / "results.json").read_text())["candidate"]["results"]
lines = [
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 585" width="940" height="585">',
    '<rect width="940" height="585" fill="#0d1d31"/>',
    '<g font-family="Helvetica,Arial,sans-serif" fill="#ecf4ff">',
]
add = lines.append


def text(x, y, word, size=16, color="#ecf4ff", anchor="start"):
    add(
        f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{word}</text>'
    )


def line(x, y, x2, y2, color="#304660", width=1):
    add(f'<path d="M{x} {y} L{x2} {y2}" stroke="{color}" stroke-width="{width}"/>')


def point(east, north):
    return round(470 - east * 222, 2), round(292 - north * 222, 2)


blue = "#80d1ff"
gold = "#ffcc73"
text(
    42, 36, "BLANCO / DECAM     /     4 SEPTEMBER 2019     /     SIX EXPOSURES IN 58 MINUTES", 14, blue
)
text(42, 79, "Measured peaks against the predicted track", 32)
text(
    42,
    111,
    "North up, west right, grid 0.5″. All six peaks lie slightly south of the prediction.",
    17,
)
for i in range(-3, 4):
    x, y = point(0.5 * i, 0)
    line(x, 135, x, 503)
for i in range(-1, 2):
    x, y = point(0, 0.5 * i)
    line(69, y, 871, y)
for i, row in enumerate(rows):
    a, b = row["fixed_window_offset_en_arcsec"]
    dx, dy = row["offset_from_prediction_en_arcsec"]
    x, y = point(a, b)
    u, v = point(a - dx, b - dy)
    line(x, y, u, v, "#9daec2", 1.6)
    add(
        f'<circle cx="{u}" cy="{v}" r="7" fill="#0d1d31" stroke="{blue}" stroke-width="3"/>'
    )
    add(f'<circle cx="{x}" cy="{y}" r="8" fill="{gold}"/>')
    if not row["reject"]:
        add(
            f'<circle cx="{x}" cy="{y}" r="13" fill="none" stroke="{gold}" stroke-width="1.7"/>'
        )
    text(
        x + [0, -8, 11, 19, 0, 0][i],
        y + [32, 36, 36, 33, 33, 33][i],
        row["utc"][11:16],
        15,
        gold,
        "middle",
    )
line(42, 513, 898, 513)
text(44, 545, "○  Predicted position", 18, blue)
text(265, 545, "●  Measured peak, UTC", 18, gold)
text(514, 545, "Ringed: the two peaks that pass the", 17)
text(514, 568, "single-exposure position checks.", 17)
add("</g></svg>")
(here / "motion.svg").write_text("\n".join(lines) + "\n")
