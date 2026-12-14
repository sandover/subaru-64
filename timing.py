"""Rank the 720 assignments of six September 2014 positions to six images."""

import csv
import itertools
import numpy as np
from scipy.ndimage import map_coordinates

rows = list(csv.DictReader(open("data/positions.csv")))[:6]
visits = list(csv.DictReader(open("data/exposures.csv")))[:6]
sky = np.load("data/sky.npz")
coords = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in rows])
ra, dec = coords.mean(axis=0)
xy = 70 + (coords - [ra, dec]) * [-3600 * np.cos(np.deg2rad(dec)), 3600] / 0.168
frames = np.stack([sky[v["visit"]] for v in visits])
order = np.arange(6)
assignments = np.array(list(itertools.permutations(order)))


def rank(data):
    votes = np.array([map_coordinates(im, xy.T[::-1], order=1) for im in data])
    scores = votes[order, assignments].sum(axis=1)
    assert np.isfinite(scores).all()
    assert scores[0] > scores[1:].max()
    print(
        "chronological",
        round(scores[0], 2),
        "other assignments at least as high",
        int((scores[1:] >= scores[0]).sum()),
    )


rank(frames)
