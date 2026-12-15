"""Fit from image patches and search starts only. Use --check to compare afterwards."""

import argparse, csv, sys
import numpy as np
from astropy.wcs import WCS
from astropy.io.fits import Header
from astropy.time import Time
from profiles import centroid, stack_fit


def fit(image, p, width, robust):
    if robust:
        r = centroid(image, width, p)
        if not r:
            return None
        return np.array(r["xy"]), r["flux_mag25"], r["within"]
    x, y = np.rint(p).astype(int)
    if np.isfinite(image[y - 7 : y + 8, x - 7 : x + 8]).sum() < 100:
        return None
    q = stack_fit(image, p, width)
    return p + q[:2], q[2], max(abs(q[:2])) < 2.98


def controls(image, p, width, robust, flux):
    # Nearby sky with and without an artificial source at a known subpixel shift.
    y, x = np.indices(image.shape)
    misses = []
    blank = []
    trials = 0
    for dy in (-23, -12, 12, 23):
        for dx in (-23, -12, 12, 23):
            start = p + [dx, dy]
            raw = fit(image, start, width, robust)
            if raw is None:
                continue
            blank.append(raw[1] >= flux)
            truth = start + np.sign([dx, dy]) * [0.75, 1.25]
            source = (
                flux
                * np.exp(-0.5 * ((x - truth[0]) ** 2 + (y - truth[1]) ** 2) / width**2)
                / (2 * np.pi * width**2)
            )
            result = fit(image + source, start, width, robust)
            trials += 1
            if result and result[2] and result[1] > 0:
                misses.append(0.168 * np.linalg.norm(result[0] - truth))
    return dict(
        trials=trials,
        empty_as_bright=sum(blank),
        interior_positive=len(misses),
        within_0_3=sum(r <= 0.3 for r in misses),
        median_error_arcsec=round(float(np.median(misses)), 4) if misses else "",
    )


def measure(frames, simulate):
    for row in csv.DictReader(open("data/starts.csv")):
        v = row["visit"]
        if v not in frames:
            continue
        image = frames[v]
        width = float(frames["width" + v])
        date = str(frames["time" + v])
        robust = date.startswith("2016-08-01")
        start = np.array([float(row["x"]), float(row["y"])])
        corner = np.rint(start) - 35
        p = start - corner
        center, flux, inside = fit(image, p, width, robust)
        sky = WCS(Header.fromstring(str(frames["wcs" + v]))).all_pix2world(
            [center + corner], 0
        )[0]
        data = dict(
            visit=v,
            utc=date,
            ra_deg=sky[0],
            dec_deg=sky[1],
            shift_arcsec=round(0.168 * np.linalg.norm(center - p), 4),
            sigma_pixels=round(width, 5),
            flux25=round(flux, 5),
            interior=inside,
            reference_visits=str(frames["refs" + v]),
        )
        if simulate:
            data.update(controls(image, p, width, robust, flux))
            data["low_recovery"] = 2 * data["within_0_3"] < data["trials"]
        yield data


def check(rows):
    expected = {
        r["utc"]: r
        for r in csv.DictReader(open("data/positions.csv"))
        if not r["source"].startswith("H")
    }
    index = {
        r["visit"]: r["utc"]
        for r in csv.DictReader(open("data/exposures.csv"))
        if r["origin"] == "project"
    }
    assert len(rows) == len(expected) == len(index) == 25 and set(index) == {
        r["visit"] for r in rows
    }
    errors = []
    for r in rows:
        t = index[r["visit"]]
        e = expected[t]
        assert abs((Time(r["utc"]) - Time(t)).sec) < 0.00101
        dr = (float(e["ra_deg"]) - r["ra_deg"]) * np.cos(np.deg2rad(r["dec_deg"]))
        errors.append(3600 * np.hypot(dr, float(e["dec_deg"]) - r["dec_deg"]))
        if errors[-1] > 0.001:
            print(r["visit"], errors[-1], file=sys.stderr)
    if "trials" in rows[0]:
        reference = {
            r["visit"]: r for r in csv.DictReader(open("data/measurements.csv"))
        }
        for r in rows:
            for key in (
                "trials",
                "within_0_3",
                "empty_as_bright",
                "interior_positive",
                "low_recovery",
            ):
                assert str(r[key]) == reference[r["visit"]][key], (r["visit"], key)
    print("25 positions, maximum difference (arcsec)", max(errors), file=sys.stderr)
    assert max(errors) < 0.001


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", default="data/stamps.npz")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    with np.load(args.file) as frames:
        rows = list(measure(frames, args.controls))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.check:
        check(rows)
