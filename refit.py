"""Reoptimize the six components of the orbit, omitting one year at a time."""

from verify import initial, directions, unit, rows, ra, dec, orbit
import numpy as np
from scipy.optimize import least_squares

east = np.c_[-np.sin(ra), np.cos(ra), np.zeros_like(ra)]
north = np.cross(unit, east)
scale = np.array([1.0, 1.0, 1.0, 0.001, 0.001, 0.001])


def residual(q):
    delta = directions(initial + q * scale) - unit
    return (
        np.column_stack([(delta * axis).sum(1) for axis in (east, north)])
        * 206264.806247
    )


def jac(q):
    return np.stack(
        [(residual(q + v) - residual(q - v)) / 2e-5 for v in np.eye(6) * 1.0e-5],
        axis=-1,
    )


from verify import future, dt_future, future_obs

forecasts = []
held_directions = np.full_like(unit, np.nan)
for year in ("all", "2014", "2015", "2016", "2017"):
    hold = np.array([r["utc"].startswith(year) for r in rows])
    fit = least_squares(
        lambda q: residual(q)[~hold].ravel(),
        np.zeros(6),
        jac=lambda q: jac(q)[~hold].reshape(-1, 6),
        max_nfev=20,
        ftol=1e-7,
    )
    assert fit.success
    held_directions[hold] = directions(initial + fit.x * scale)[hold]
    error = residual(fit.x)[hold if hold.any() else ~hold]
    rms = np.sqrt(np.mean(np.sum(error**2, axis=1)))
    print(year, round(rms, 4), flush=True)

    forecasts.append(directions(initial + fit.x * scale, dt_future, future_obs))
    assert (
        abs(
            rms
            - {
                "all": 0.152,
                "2014": 0.232,
                "2015": 0.135,
                "2016": 0.306,
                "2017": 0.135,
            }[year]
        )
        < 0.004
    )
vectors = np.array(forecasts)
sky = vectors[0]
a = np.rad2deg(np.arctan2(sky[:, 1], sky[:, 0])) % 360
d = np.rad2deg(np.arcsin(sky[:, 2]))
spread = np.linalg.norm(vectors[1:] - sky, axis=2).max(axis=0) * 206264.806247
for i in range(0, len(sky), 2):
    print(
        future[i].isot,
        round(a[i], 5),
        round(d[i], 5),
        round(spread[i], 1),
        round((a[i + 1] - a[i]) * 3600 * np.cos(np.deg2rad(d[i])), 2),
        round((d[i + 1] - d[i]) * 3600, 2),
    )

# Post-selection sensitivity check. Keep the published solution and spread unchanged.
import csv

weak = {
    r["visit"]
    for r in csv.DictReader(open("data/measurements.csv"))
    if 2 * int(r["within_0_3"]) < int(r["trials"])
}
times = {
    r["utc"] for r in csv.DictReader(open("data/exposures.csv")) if r["visit"] in weak
}
omit = np.array([r["utc"] in times for r in rows])
assert omit.sum() == len(weak) == 3
trim = least_squares(
    lambda q: residual(q)[~omit].ravel(),
    np.zeros(6),
    jac=lambda q: jac(q)[~omit].reshape(-1, 6),
    max_nfev=20,
    ftol=1e-7,
)
assert trim.success
err = np.linalg.norm(residual(trim.x), axis=1)
shift = directions(initial + trim.x * scale, dt_future, future_obs) - sky
print(
    "Omitted visits",
    sorted(weak),
    "retained RMS",
    np.sqrt(np.mean(err[~omit] ** 2)),
    "held-out RMS",
    np.sqrt(np.mean(err[omit] ** 2)),
    "forecast shifts (arcsec)",
    np.linalg.norm(shift[::2], axis=1) * 206264.806247,
)
