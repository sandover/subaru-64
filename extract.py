"""Extract fixed-sky cutouts from the original HSC PDR3 warps."""

import csv, hashlib, io, sys, tarfile
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, gaussian_filter

visits = list(csv.DictReader(open("data/exposures.csv")))
rows = list(csv.DictReader(open("data/positions.csv")))
bydate = {}
for r in rows:
    bydate.setdefault(r["utc"][:10], []).append(
        [float(r["ra_deg"]), float(r["dec_deg"])]
    )
y, x = np.mgrid[-70:71, -70:71] * 0.168
maps = {}
for name in sorted(set(v["archive"] for v in visits)):
    with tarfile.open(Path(sys.argv[1]) / name) as tar:
        for v, r in zip(visits, rows, strict=True):
            if v["archive"] != name:
                continue
            raw = tar.extractfile(v["member"]).read()
            assert hashlib.sha256(raw).hexdigest() == v["sha256"]
            ra, dec = np.mean(bydate[r["utc"][:10]], axis=0)
            with fits.open(io.BytesIO(raw)) as h:
                w = WCS(h[1].header)
                a, b = w.all_world2pix(
                    ra - x / (3600 * np.cos(np.deg2rad(dec))), dec + y / 3600, 0
                )
                flags = sum(
                    1 << i
                    for k, i in h[2].header.items()
                    if k.startswith("MP_")
                    and k
                    not in ("MP_DETECTED", "MP_DETECTED_NEGATIVE", "MP_NOT_DEBLENDED")
                )
                good = (
                    (h[2].data.astype(int) & flags == 0)
                    & (h[3].data > 0)
                    & np.isfinite(h[1].data)
                )
                field = map_coordinates(
                    np.where(good, h[1].data, np.nan), [b, a], order=1, cval=np.nan
                )
                light = gaussian_filter(np.nan_to_num(field), 1.15)
                light[
                    gaussian_filter(np.isfinite(field).astype(float), 1.15) < 0.97
                ] = np.nan
                light -= np.nanmedian(light)
                maps[v["visit"]] = (light / (1.4826 * np.nanmedian(abs(light)))).astype(
                    "f4"
                )
np.savez_compressed("data/sky.npz", **maps)
print(len(maps))
