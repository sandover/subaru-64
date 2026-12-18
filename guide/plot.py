"""Render the review figure from the released tables to a supplied PNG path."""

import sys
from pathlib import Path
import csv
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
rows = []
with (root / "data/orders.csv").open() as f:
    for row in csv.DictReader(f):
        if (
            row["radius_px"] == "3"
            and row["chronological"] not in ("", "masked")
            and row["fixed"]
        ):
            v = float(row["chronological"]) - float(row["fixed"])
            rows.append((row["utc"], v, f"{v:+.3f}", row["utc"].startswith("2017")))
fig = plt.figure(figsize=(10, 2.15 + len(rows) * 0.39))
ink = "#18354a"
height = fig.get_figheight()
fig.text(
    0.04,
    1 - 0.40 / height,
    "A stationary source nearly ties the moving track in June 2017",
    size=15,
    weight="bold",
    color=ink,
)
fig.text(
    0.04,
    1 - 0.73 / height,
    "The comparison uses the same search radius for both models. Negative values favor stationary light.",
    size=10,
    color="#385369",
)
ax = fig.add_axes([0.18, 0.78 / height, 0.65, 1 - 1.72 / height])
ax.set_axisbelow(True)
ax.grid(axis="x", color="#e0e8ed")
ax.spines[:].set_visible(False)
ax.tick_params(length=0, colors=ink, pad=7)
ax.axvline(0, color="#8c9ca9", lw=1)
for i, (label, value, display, selected) in enumerate(rows):
    color = "#ab4a15" if selected else "#086e77"
    ax.barh(i, value, height=0.5, color=color)
    ax.text(
        1.045,
        i,
        display,
        transform=ax.get_yaxis_transform(),
        color=color,
        weight="bold",
        va="center",
        size=11,
    )
ax.set(
    yticks=range(len(rows)),
    yticklabels=[r[0] for r in rows],
    ylim=(len(rows) - 0.45, -0.55),
)
ax.set_xlabel(
    "Time-ordered score minus fixed score   •   Three-pixel search radius",
    color=ink,
    labelpad=8,
)
ax.set_xlim(left=-0.5)
fig.savefig(sys.argv[1], dpi=165)
