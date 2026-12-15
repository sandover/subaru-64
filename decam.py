"""Inspect the nominal four-season positions on archived DECam detectors."""
import csv
import json
import gzip
from pathlib import Path

from astropy.wcs import WCS
import numpy as np

base = Path("other")
headers = json.loads(gzip.decompress((base/"wcs.json.gz").read_bytes()))
with (base/"detectors.csv").open("w") as stream:
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(["exposure","band","nearest_chip","margin_px","approximate_depth"])
    for row in json.loads((base/"decam.json").read_text()):
        n = row["expnum"]
        if str(n) not in headers:
            continue
        primary, *chips = headers[str(n)]
        trials = []
        for chip in chips:
            if "CTYPE1" not in chip:
                continue
            wcs = WCS(chip, naxis=2)
            x,y = wcs.all_world2pix([row["forecast_deg"]],0,quiet=True)[0]
            margin = min(x,y,chip["NAXIS1"]-1-x,chip["NAXIS2"]-1-y)
            if np.isfinite(margin):
                trials.append((margin,chip["EXTNAME"],chip))
        edge,name,best = max(trials)
        zp = best.get("MAGZERO",primary.get("MAGZERO"))
        noise = primary.get("SKYNOISE")
        width = best.get("FWHM")
        depth = ""
        if width and noise and zp and edge >= 0:
            depth = round(float(zp-2.5*np.log10(5*noise*np.sqrt(4*np.pi)*width/2.355)),2)
        out.writerow([n,row["band"],name,round(float(edge),2),depth])
