"""Recompute control counts from the archived per-exposure samples."""
import numpy as np


def check(label, samples, counts):
    values = samples.clip(-5, 5).mean(axis=0)
    valid = np.isfinite(values).all(axis=0)
    assert valid[0]
    valid[0] = False
    ranks = (values[:,valid] >= values[:,0,None]).sum(axis=1)
    print(label, values[:,0], ranks, "of", sum(valid))
    assert tuple(ranks[:len(counts)]) == counts


check("August 2013", np.load("early.npz")["scores"], (75,98,135,155))
check("August 2016", np.load("august.npz")["scores"], (160,173,163))
check("September 2016", np.load("september.npz")["scores"], (9,12,13))
for filename, july, joint in [("wfi-samples",53,44),("alternate",54,48)]:
    values = np.load(filename+".npz")["values"]
    check(filename+" July", values[:2], (july,))
    check(filename+" all", values, (joint,))

# The smaller translated grid is a subset of the larger one.
import json
from pathlib import Path
wide = np.load("wide.npz")
near = (np.max(np.abs(wide["offset"]),axis=1) <= 25)
pairs = json.loads(Path("paired.json").read_text())
np.testing.assert_allclose(wide["results"][:,:2,near],
                          [[r["own"],r["other"]] for r in pairs],atol=.001)
