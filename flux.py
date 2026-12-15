"""Test a four-season orbit on DECam at nominal, reversed and fixed positions."""

import argparse
import hashlib
import json
from pathlib import Path
import re

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path("other")


def scatter(values):
    return 1.4826*np.nanmedian(np.abs(values-np.nanmedian(values)))


class Detector:
    def __init__(self, path):
        exposure, name = re.match(r"([0-9]+)-([NS][0-9]+)", path.name).groups()
        self.exposure = int(exposure)
        self.name = name
        with fits.open(path, memmap=True) as hdus:
            assert len(hdus) == 2 and hdus[0].header["EXPNUM"] == self.exposure and hdus[1].name == name
            hdr = hdus[1].header
            self.wcs = WCS(hdr, naxis=2)
            self.fwhm = hdr.get("FWHM")
            self.zpt = hdr.get("MAGZERO", hdus[0].header.get("MAGZERO"))
            image = hdus[1].data.astype(np.float32)
        assert self.fwhm and 1 < self.fwhm < 12
        finite = np.isfinite(image) & (image != 0)
        image[~finite] = np.median(image[finite])
        sigma = self.fwhm / 2.354820045
        width = 4 * sigma
        yy, xx = np.mgrid[-40:41, -40:41]
        psf = np.exp(-(xx**2 + yy**2) / (2*sigma**2))
        psf /= psf.sum()
        response = (gaussian_filter(psf,sigma) - gaussian_filter(psf,width))[40,40]
        self.flux = (gaussian_filter(image,sigma) - gaussian_filter(image,width)) / response
        self.clean = gaussian_filter(finite.astype(np.float32), 2*sigma) >= .995
        with path.open("rb") as file:
            self.sha = hashlib.file_digest(file, "sha256").hexdigest()

    def value(self, xy):
        x, y = xy.T
        vals = map_coordinates(self.flux, [y,x], order=1, mode="constant", cval=np.nan)
        clean = map_coordinates(self.clean.astype(np.float32), [y,x], order=1,
                                mode="constant", cval=0) > .99
        return np.where(clean, vals, np.nan)

    def measure(self, coordinates):
        xy = self.wcs.all_world2pix([coordinates], 0, quiet=True)[0]
        if not np.isfinite(self.value(xy[None, :])[0]):
            return None
        axis = np.arange(-80,81,8)
        dx,dy = np.meshgrid(axis,axis)
        offsets = np.c_[dx.ravel(), dy.ravel()]
        sky_at_offsets = self.value(xy + offsets[np.linalg.norm(offsets,axis=1)>=20])
        sky_at_offsets = sky_at_offsets[np.isfinite(sky_at_offsets)]
        noise = scatter(sky_at_offsets)
        background = np.nanmedian(sky_at_offsets)
        radius = 1.5 / .263
        axis = np.arange(-radius,radius+.01,.5)
        dx,dy = np.meshgrid(axis,axis)
        peak_offsets = np.c_[dx.ravel(),dy.ravel()]
        trial = peak_offsets[np.linalg.norm(peak_offsets,axis=1)<=radius]
        values = self.value(xy + trial)
        best = np.nanargmax(values)
        nominal = float(self.value(xy[None, :])[0])
        return dict(flux=nominal, offsets=sky_at_offsets.tolist(),
                    as_high=int(sum(sky_at_offsets >= nominal)),
                    radec=coordinates, xy=xy.tolist(), local_noise_counts=float(noise),
                    score=float((self.value(xy[None, :])[0]-background)/noise),
                    depth_mag=float(self.zpt - 2.5*np.log10(5*noise)) if self.zpt is not None else None,
                    peak_score=float((values[best]-background)/noise),
                    peak_radec=self.wcs.all_pix2world([xy+trial[best]],0)[0].tolist(),
                    peak_offset_arcsec=float(np.linalg.norm(trial[best])*.263))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path)
    args = parser.parse_args()
    rows = {r["expnum"]:r for r in json.loads((HERE/"decam.json").read_text())}
    path = HERE/"flux.json"
    if args.files:
        data = {}
        ids = sorted(int(file.name.split("-")[0]) for file in args.files)
        assert len(set(ids)) == len(ids)
        for file in sorted(args.files):
            image = Detector(file)
            row = rows[image.exposure]
            result = image.measure(row["forecast_deg"])
            group = sorted([j for j in ids if rows[j]["band"] == row["band"]
                            and rows[j]["utc_start"][:10] == row["utc_start"][:10]],
                           key=lambda j:rows[j]["utc_start"])
            if len(group) > 1 and result:
                mean = np.mean([rows[j]["forecast_deg"] for j in group],axis=0)
                other = group[::-1][group.index(image.exposure)]
                a = np.arange(-80,81,8)
                offsets = np.array(np.meshgrid(a,a)).reshape(2,-1).T
                offsets = offsets[np.linalg.norm(offsets,axis=1)>=20]
                result["grid"] = {}
                for name,pos in (("moving",row["forecast_deg"]), ("fixed",mean),
                                 ("reverse",rows[other]["forecast_deg"])):
                    point = image.wcs.all_world2pix([pos],0)[0]
                    values = image.value(point+np.vstack(([0,0],offsets)))
                    result["grid"][name] = [float(x) if np.isfinite(x) else None for x in values]
            data[str(image.exposure)] = dict(chip=image.name, sha256=image.sha,
                band=row["band"], zero=image.zpt, fwhm=image.fwhm, measurement=result)
            del image
        path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    groups = {}
    for n, entry in json.loads(path.read_text()).items():
        sample = entry["measurement"]
        if not sample:
            print(n, "masked")
            continue
        if "grid" in sample:
            key = rows[int(n)]["utc_start"][:10],entry["band"]
            groups.setdefault(key,[]).append(entry)
        field = np.array(sample["offsets"])
        score = (sample["flux"]-np.median(field))/scatter(field)
        assert abs(score-sample["score"]) < .001
        assert sum(field>=sample["flux"]) == sample["as_high"]
        print(n, entry["band"], round(score,2), sample["as_high"], "of", len(field),
              "depth",sample["depth_mag"])


    for key, group in groups.items():
        factors = [10**(.4*(r["zero"]-25)) for r in group]
        weights = np.array([(f/r["measurement"]["local_noise_counts"])**2
                            for f,r in zip(factors,group)])
        print(key, "exposures",len(group))
        for model in ("moving","fixed","reverse"):
            values = np.array([(np.array(r["measurement"]["grid"][model],float)
                      -np.median(r["measurement"]["offsets"]))/f for f,r in zip(factors,group)])
            score = weights @ values/np.sqrt(weights.sum())
            print(model,round(score[0],3),sum(score[1:]>=score[0]),"of",sum(np.isfinite(score[1:])))


if __name__ == "__main__":
    main()
