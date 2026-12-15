"""Rebuild the fitting images from individual HSC PDR3 warps, without final positions."""

import csv, hashlib, io, sys, tarfile, warnings
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
from profiles import empirical_width, blur


def read(body, strict):
    with fits.open(io.BytesIO(body)) as h:
        header = h[0].header
        midpoint = Time(header["DATE-AVG"], scale=header["TIMESYS"].lower()).utc
        # Match the original UTC MJD serialization at half-millisecond ties.
        date = Time(midpoint.mjd, format="mjd", scale="utc").isot
        data = h[1].data.astype(float) * (1e10 / header["FLUXMAG0"])
        allowed = {"MP_DETECTED", "MP_DETECTED_NEGATIVE"}
        if not strict:
            allowed.add("MP_NOT_DEBLENDED")
        bad = sum(
            1 << v
            for k, v in h[2].header.items()
            if k.startswith("MP_") and k not in allowed
        )
        data[
            ((h[2].data.astype(int) & bad) != 0)
            | ~(h[3].data > 0)
            | ~np.isfinite(h[3].data)
        ] = np.nan
        return date, WCS(h[1].header), data


def prepare(folder):
    starts = {int(r["visit"]): r for r in csv.DictReader(open("data/starts.csv"))}
    groups = {}
    for r in csv.DictReader(open("data/exposures.csv")):
        if r["origin"] == "project":
            key = r["archive"], r["member"].split("/")[-2].split("-")[0], r["utc"][:10]
            groups.setdefault(key, {})[int(r["visit"])] = r
    output = {}
    for (archive, group, day), targets in groups.items():
        strict = day == "2016-08-01"
        frames = {}
        refs = {}
        widths = {}
        with tarfile.open(folder / archive) as tar:
            for m in tar:
                if (
                    not m.name.endswith(".fits")
                    or m.name.split("/")[-2].split("-")[0] != group
                ):
                    continue
                v = int(m.name.split("-")[-1][:-5])
                body = tar.extractfile(m).read()
                stamp, w, d = read(body, strict)
                if v in targets:
                    if (
                        hashlib.sha256(body).hexdigest() != targets[v]["sha256"]
                        or abs((Time(stamp) - Time(targets[v]["utc"])).sec) > 0.00101
                    ):
                        raise ValueError((v, stamp))
                    frames[v] = (stamp, w, d)
                elif not stamp.startswith(day):
                    threshold = {
                        "2014-09-22": 0.08,
                        "2015-08-08": 0.5,
                        "2016-08-01": 0.07,
                    }.get(day, 0.05)
                    if np.isfinite(d).mean() > threshold:
                        refs[v] = d
                if strict and (v in frames or v in refs):
                    row = starts[v]
                    widths[v] = empirical_width(
                        d,
                        np.array([float(row["x"]), float(row["y"])]),
                        float(row["seeing_arcsec"] or 0),
                    )[0]
        if frames.keys() != targets.keys():
            raise ValueError((day, frames.keys()))
        if strict:
            native = [widths[v] for v in frames]
            common = max(np.percentile(native, 90) * 1.08, max(native) * 1.015)
            refs = {v: d for v, d in refs.items() if widths[v] <= 1.35 * common}
            common = max(common, max(widths[v] for v in refs) * 1.025)

            def smooth(v, d):
                return blur(d, np.sqrt(max(0, common**2 - widths[v] ** 2)))

            refs = {v: smooth(v, d) for v, d in refs.items()}
        if day == "2016-09-05":
            refs = {}
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="All-NaN slice")
            template = np.nanmedian(list(refs.values()), axis=0) if refs else 0
        for v, (stamp, w, d) in frames.items():
            r = starts[v]
            p = np.array([float(r["x"]), float(r["y"])])
            sigma = {"2016-09-05": 1.3, "2015-08-08": 2.0}.get(
                day, max(1.0, float(r["seeing_arcsec"] or 0.7) / 0.3956)
            )
            if strict:
                d = smooth(v, d)
                sigma = common
            x, y = np.rint(p).astype(int)
            stamp_data = (d - template)[y - 35 : y + 36, x - 35 : x + 36]
            if stamp_data.shape != (71, 71):
                raise ValueError(v)
            output[str(v)] = stamp_data
            output[f"wcs{v}"] = w.to_header().tostring()
            output[f"width{v}"] = sigma
            output[f"time{v}"] = stamp
            output[f"refs{v}"] = ",".join(map(str, sorted(refs)))
        print(day, group, len(frames), "targets", len(refs), "references")
    if len(output) != 25 * 5:
        raise ValueError("Expected 25 exposures")
    return output


if __name__ == "__main__":
    np.savez_compressed(sys.argv[2], **prepare(Path(sys.argv[1])))
