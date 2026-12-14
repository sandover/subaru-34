"""Draw the encounter and gravity control using the nominal path."""

import subprocess

import numpy as np

series = [np.loadtxt(f"path-{i}.csv", delimiter=",", skiprows=1) for i in (1, 0)]
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="862" viewBox="0 0 1200 862"><rect width="1200" height="862" fill="#0b2033"/><g font-family="Helvetica,Arial" fill="#f0f4fa">'
]


def text(x, y, s, size=21, color="#f0f4fa", weight=400, anchor="start"):
    svg.append(
        f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{s}</text>'
    )


def line(x, y, u, v, color="#35516b"):
    svg.append(f'<path d="M{x} {y} L{u} {v}" stroke="{color}" stroke-width="1.5"/>')


def X(year):
    return 120 + (year - 2020) * 12


blue = "#66e0eb"
gold = "#ffca74"
gray = "#b5c9da"
text(62, 60, "SUBARU 34    /    ORBIT PREDICTION", 19, blue, 700)
text(60, 120, "What happens when Neptune pulls?", 48, weight=700)
text(
    62,
    163,
    "If the proposed sightings belong together, the closest pass comes in 2051.",
    25,
    gray,
)
for top, title, ticks, limits in [
    (245, "Distance to Neptune  (AU)", [0, 5, 10, 15, 20], (0, 22)),
    (535, "Change in orbit size  (AU)", [0, -0.4, -0.8, -1.2], (-1.4, 0.15)),
]:
    text(62, top - 18, title, 24, weight=700)

    def Y(u):
        return top + 185 * (limits[1] - u) / (limits[1] - limits[0])

    for v in ticks:
        line(120, Y(v), 1080, Y(v))
        text(101, Y(v) + 6, str(v), 18, gray, anchor="end")
    line(X(2051.2), top, X(2051.2), top + 185, "#8296a4")
    for row, col in zip(series, [blue, gold]):
        if top == 245 and col == gold:
            continue
        vals = row[:, 1] if top == 245 else row[:, 2] - row[0, 2]
        pts = " ".join(
            f"{X(t):.2f},{Y(v):.2f}"
            for t, v in zip(row[:, 0], vals)
            if 2020 <= t <= 2100
        )
        svg.append(
            f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="4"/>'
        )
for y in range(2020, 2101, 10):
    text(X(y), 753, str(y), 19, gray, anchor="middle")
text(518, 388, "1.86 AU", 23, blue, 700)
text(695, 548, "Without Neptune’s gravity", 21, gold, 700)
text(785, 663, "With Neptune’s gravity", 21, blue, 700)
text(
    62,
    805,
    "One AU spans the average Earth–Sun distance. Orbit size means half the long axis of the orbit.",
    20,
    gray,
)
text(
    62,
    836,
    "Brandon Harvey  ·  Simulations from the 2018 fit  ·  REBOUND / JPL DE440s",
    17,
    gray,
)
svg.append("</g></svg>")
subprocess.run(
    ["rsvg-convert", "-o", "neptune.png"], input="".join(svg).encode(), check=True
)
