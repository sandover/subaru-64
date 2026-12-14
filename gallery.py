"""Fixed sky per night. Compare the measured track with nearby parallel paths."""

import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.ndimage import map_coordinates

rows = list(csv.DictReader(open("data/positions.csv")))
visits = list(csv.DictReader(open("data/exposures.csv")))
maps = np.load("data/sky.npz")
dates = sorted(set(r["utc"][:10] for r in rows))
summary = []


def night(day):
    group = [(r, v) for r, v in zip(rows, visits, strict=True) if r["utc"][:10] == day]
    xy = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r, v in group])
    center = xy.mean(0)
    xy = (xy - center) * [-3600 * np.cos(np.deg2rad(center[1])), 3600]
    images = np.stack([maps[v["visit"]] for r, v in group])
    offsets = np.array(
        [(0, 0)]
        + [
            (x, y)
            for x in range(-54, 55, 9)
            for y in range(-54, 55, 9)
            if np.hypot(x, y) > 14
        ]
    )
    scores = np.array(
        [
            map_coordinates(
                im, (70 + pt / 0.168 + offsets).T[::-1], order=1, cval=np.nan
            )
            for im, pt in zip(images, xy)
        ]
    )
    med = np.median(scores, axis=0)
    controls = med[1:][np.isfinite(med[1:])]
    summary.append(
        [
            day,
            len(group),
            round(med[0], 2),
            sum(controls >= med[0]) if np.isfinite(med[0]) else "",
            len(controls),
        ]
    )
    return group, xy, images


def draw(ax, item, mark, span):
    (r, v), pt, im = item
    ax.imshow(
        im,
        origin="lower",
        extent=(-11.844, 11.844, -11.844, 11.844),
        cmap="gray",
        vmin=-2.4,
        vmax=5.5,
    )
    ax.set(xlim=(-span, span), ylim=(-3.6, 3.6))
    ax.axis("off")
    ax.set_title(
        f"{r['utc'][11:19]}   ·   {v['filter']}   /   {v['visit']}",
        color="#22425b",
        loc="left",
        fontsize=11,
    )
    if mark:
        ax.add_patch(Circle(pt, 0.85, fill=False, color="#ffca51", lw=1.35))


nights = [night(day) for day in dates]
with open("data/controls.csv", "w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["date", "frames", "median", "as_high", "controls"])
    writer.writerows(summary)
for marks in (True, False):
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.0), facecolor="#f8f7f2")
    fig.subplots_adjust(
        left=0.04, right=0.96, top=0.78, bottom=0.12, wspace=0.06, hspace=0.32
    )
    fig.text(
        0.04,
        0.926,
        "SUBARU    /    HYPER SUPRIME-CAM                                     22 SEPTEMBER 2014    ·    UTC",
        color="#126e66",
        weight="bold",
        size=12,
    )
    fig.text(
        0.04,
        0.835,
        "Three hours of motion in six exposures",
        color="#142e43",
        weight="bold",
        size=24,
    )
    for ax, item in zip(axes.flat, zip(*nights[0])):
        draw(ax, item, marks, 5.5)
    fig.text(
        0.04,
        0.038,
        "11″ × 7.2″   ·   North up, east left    /    Subaru Telescope, NAOJ & HSC Collaboration    /    Brandon Harvey",
        size=11,
        color="#22425b",
    )
    fig.savefig("figures/" + ("trail" if marks else "plain") + ".png", dpi=155)
    plt.close(fig)
fig, axes = plt.subplots(10, 2, figsize=(10, 24), facecolor="#f8f7f2")
fig.subplots_adjust(
    left=0.20, right=0.96, top=0.95, bottom=0.03, hspace=0.41, wspace=0.05
)
fig.text(
    0.04,
    0.974,
    "First and last exposures   /   UTC",
    size=20,
    weight="bold",
    color="#142e43",
)
for day, pair, items in zip(dates, axes, nights):
    group = list(zip(*items))
    for ax, i in zip(pair, (0, -1)):
        draw(ax, group[i], True, 7)
    pair[0].text(
        -0.46, 0.5, day, transform=pair[0].transAxes, weight="bold", color="#126e66"
    )
fig.text(
    0.04,
    0.012,
    "14″ × 7.2″   ·   North up, east left    /    NAOJ & HSC Collaboration    /    Brandon Harvey",
)
fig.savefig("figures/nights.png", dpi=135)
fig, ax = plt.subplots(figsize=(10.8, 4.7), facecolor="#f8f7f2")
fig.subplots_adjust(left=0.095, right=0.975, bottom=0.2, top=0.81)
ax.set_facecolor("#f8f7f2")
for year, color in zip(
    ("2014", "2015", "2016", "2017"), ("#99431c", "#126e66", "#534298", "#15567e")
):
    group = [r for r in rows if r["utc"].startswith(year)]
    a = [float(r["ra_deg"]) for r in group]
    b = [float(r["dec_deg"]) for r in group]
    ax.scatter(a, b, color=color, s=40)
    ax.annotate(
        year,
        (a[0], b[0]),
        xytext=(5, 10),
        textcoords="offset points",
        color=color,
        weight="bold",
    )
ax.set_xlim(354.65, 351.53)
ax.set_ylim(0.1, 1.9)
ax.set_xlabel("Right ascension (degrees)   ·   East to the left")
ax.set_ylabel("Declination (degrees)")
ax.grid(alpha=0.25)
ax.set_axisbelow(True)
ax.spines[["right", "top"]].set_visible(False)
fig.text(
    0.09,
    0.90,
    "Where Subaru saw the candidate",
    size=19,
    weight="bold",
    color="#142e43",
)
fig.text(
    0.09,
    0.035,
    "Each point represents one measurement. Nearby positions overlap at this scale.",
    color="#22425b",
)
fig.savefig("figures/sky.png", dpi=140)
