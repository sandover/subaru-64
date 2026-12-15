"""Measure single-filter OmegaCAM sequences at the predicted, fixed and reversed positions."""
from pathlib import Path
import hashlib
import json
import sys
import warnings

import numpy as np
from astropy.wcs import FITSFixedWarning
from omega import HERE, predictions, NOISE_OFFSETS, SCALE, calibrate, move, observe, sigma_mad


def extract(source, output):
    records = json.loads((HERE/"omega.json").read_text())
    rows = records["datasets"]
    sky = predictions(rows)
    offsets = np.vstack(([0,0], NOISE_OFFSETS*SCALE))
    results = json.loads(output.read_text()) if output.exists() else {}
    for band in "igur":
        indices = [i for i,r in enumerate(rows) if r["filter_path"][0] == band]
        center = sky[indices].mean(0)
        for i,j in zip(indices, reversed(indices)):
            key = rows[i]["dp_id"]
            if key in results:
                continue
            files = list(source.glob(key+"*fits*"))
            if not files:
                continue
            assert len(files)==1
            with files[0].open("rb") as f:
                digest = hashlib.file_digest(f,"sha256").hexdigest()
            # The PS1 catalog lacks u. Use g stars as a relative calibration only.
            if band == "u":
                rows[i]["filter_path"]="g_proxy"
            frame = calibrate(files[0], HERE/"stars.csv", records)
            assert frame[-1]["dataset"] == key
            result = dict(band=band, sha256=digest, calibration=frame[-1],
                          forecast_deg=sky[i].tolist())
            if band == "u":
                result["calibration"]["proxy_zero"] = result["calibration"].pop("zero_ab")
            for name, point in (("moving",sky[i]), ("fixed",center), ("reverse",sky[j])):
                result[name] = observe(frame,move(point,offsets)).tolist()
            results[key] = result
            output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
            print(key, flush=True)


def compare(data):
    flux = np.array([r["moving"] for r in data])
    base = np.median(flux[:,1:],axis=1)
    error = np.array([sigma_mad(v[1:]) for v in flux])
    weight = error**-2
    def stack(key):
        values = np.array([r[key] for r in data])
        return weight @ (values-base[:,None])/np.sqrt(weight.sum())
    moving, fixed, reverse = [stack(k) for k in ("moving","fixed","reverse")]
    print(data[0]["band"], "frames", len(data))
    for key, v in (("moving", moving), ("fixed", fixed), ("reverse",reverse),
                   ("difference",moving-fixed)):
        print(key, round(v[0],3), "controls at least as high", sum(v[1:]>=v[0]), "of", len(v)-1)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=FITSFixedWarning)
    output = HERE/"sequences.json"
    if len(sys.argv)==2:
        extract(Path(sys.argv[1]), output)
    data = json.loads(output.read_text())
    rows = json.loads((HERE/"omega.json").read_text())["datasets"]
    for row, p in zip(rows, predictions(rows)):
        if row["dp_id"] in data:
            np.testing.assert_allclose(data[row["dp_id"]]["forecast_deg"],p,atol=1e-7,rtol=0)
    for band in "ugir":
        group = [data[key] for key in sorted(data) if data[key]["band"] == band]
        if group:
            compare(group)
