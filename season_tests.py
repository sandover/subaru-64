"""Retrospective image tests with centers predicted from the other three years."""
import csv
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from refit import held_directions, rows
from contrast import contrast
contrasts = []

images = np.load("data/sky.npz")
visits = list(csv.DictReader(Path("data/exposures.csv").open()))
assert [r["utc"] for r in rows] == [v["utc"] for v in visits]
assert np.isfinite(held_directions).all()
x, y, z = held_directions.T
sky = np.rad2deg(np.c_[np.arctan2(y, x), np.arcsin(z)])
sky[:, 0] %= 360
offsets = np.array([(0, 0)] + [
    (i, j) for i in range(-54, 55, 9) for j in range(-54, 55, 9)
    if np.hypot(i, j) > 14
])


def sample(im, xy):
    return map_coordinates(im, xy.T[::-1], order=1, cval=np.nan)


def test(date):
    idx = [i for i, row in enumerate(rows) if row["utc"][:10] == date]
    # Registration of the fixed grid in sky.npz, not a fit to the image.
    center = np.mean([[float(rows[i][k]) for k in ("ra_deg", "dec_deg")] for i in idx], axis=0)
    scale = 3600 / .168 * np.array([-np.cos(np.deg2rad(center[1])), 1])
    xy = 70 + (sky[idx] - center) * scale
    frames = [images[visits[i]["visit"]] for i in idx]
    contrasts.append(contrast(date, frames, xy, offsets))
    values = np.array([sample(im, p + offsets) for im, p in zip(frames, xy)])
    scores = np.median(values, axis=0)
    if not np.isfinite(scores[0]):
        return [date, len(idx), "masked"] + [""] * 7
    controls = scores[1:][np.isfinite(scores[1:])]
    # A stationary point at any predicted position, or at the nightly mean.
    matrix = np.array([sample(im, np.vstack((xy, xy.mean(0)))) for im in frames])
    fixed = np.median(matrix, axis=0)
    orders = np.array(list(permutations(range(len(idx)))))
    trials = np.median(matrix[np.arange(len(idx)), orders], axis=1)
    assert np.isclose(trials[0], scores[0])
    return [date, len(idx), round(float(scores[0]), 3),
            sum(controls >= scores[0]), len(controls),
            round(float(np.nanmax(fixed)), 3), sum(np.isfinite(fixed)),
            round(float(trials[-1]), 3), sum(trials[1:] >= scores[0]),
            sum(np.isfinite(trials[1:]))]


with open("data/season-tests.csv", "w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["utc", "frames", "predicted", "parallel_as_high", "parallel_valid",
                     "best_fixed", "fixed_valid", "reversed", "orders_as_high", "orders_valid"])
    for date in sorted(set(r["utc"][:10] for r in rows)):
        writer.writerow(test(date))

with open("data/contrast.csv", "w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["utc", "moving", "fixed", "difference", "moving_as_high",
                     "difference_as_high", "valid_controls"])
    writer.writerows(contrasts)
