"""Refit the local offset for every within-night reassignment of times."""
import csv
from itertools import permutations

import numpy as np
from scipy.ndimage import map_coordinates

from season_tests import images, rows, visits, sky


def rank(date, width):
    idx = [i for i,r in enumerate(rows) if r["utc"][:10] == date]
    center = np.mean([[float(rows[i][k]) for k in ("ra_deg","dec_deg")] for i in idx], axis=0)
    scale = 3600/.168 * np.array([-np.cos(np.deg2rad(center[1])),1])
    xy = 70 + (sky[idx]-center)*scale
    points = np.vstack((xy,xy.mean(0)))
    grid = np.arange(-width,width+1)
    offsets = np.array(np.meshgrid(grid,grid)).reshape(2,-1)
    sample = (points.T[:,:,None]+offsets[:,None,:])[::-1]
    values = np.array([map_coordinates(images[visits[i]["visit"]],sample,
                                        order=1,cval=np.nan) for i in idx])
    valid = np.isfinite(values).all(axis=(0,1))
    n = len(idx)
    orders = np.array(list(permutations(range(n))))
    result = [date,width,int(valid.sum()),len(orders)-1]
    if not valid.any():
        return result + [""]*4
    values = np.clip(values[:,:,valid],-5,5)
    fixed = values[:,-1,:].mean(axis=0).max()
    scores = values[np.arange(n),orders].mean(axis=1).max(axis=1)
    return result + [sum(scores[1:] >= scores[0]-1e-10),
                     *(round(float(v),3) for v in [scores[0],scores[-1],fixed])]


import sys
output = [["utc","radius_px","valid_offsets","other_orders","as_high",
           "chronological","reversed","fixed"]]
for date in sorted({r["utc"][:10] for r in rows}):
    for width in [3,9,18]:
        output.append(rank(date,width))

if "--check" in sys.argv:
    with open("data/orders.csv") as stream:
        for row, expected in zip(output,csv.reader(stream),strict=True):
            assert list(map(str,row[:5])) == expected[:5]
            if row[5] in ("chronological",""):
                assert row[5:] == expected[5:]
            else:
                np.testing.assert_allclose(row[5:],np.array(expected[5:],float),
                                           atol=.00101,rtol=0)
else:
    with open("data/orders.csv","w") as stream:
        csv.writer(stream,lineterminator="\n").writerows(output)
