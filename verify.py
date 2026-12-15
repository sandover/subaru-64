"""Check positions.csv in barycentric coordinates with no project imports or downloads."""

from pathlib import Path
import csv
import json
import numpy as np
from astropy import units as u
from astropy.coordinates import (
    EarthLocation,
    get_body_barycentric,
    get_body_barycentric_posvel,
)
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

iers.conf.auto_download = False
folder = Path(__file__).resolve().parent / "data"
orbit = json.loads((folder / "adopted.json").read_text())
rows = list(csv.DictReader((folder / "positions.csv").open()))
assert len(rows) == 35 and len(set(r["utc"][:10] for r in rows)) == 10
assert {r["station"] for r in rows} == {"T09"}
lon = np.deg2rad(204.52396)
site = EarthLocation.from_geocentric(
    *(6378.137 * np.array([0.941711 * np.cos(lon), 0.941711 * np.sin(lon), 0.337239])),
    unit=u.km,
)
times = Time([float(r["mjd_utc"]) for r in rows], format="mjd", scale="utc")
obs = (
    (get_body_barycentric("earth", times).xyz + site.get_gcrs(times).cartesian.xyz)
    .to_value(u.au)
    .T
)
epoch = Time(orbit["epoch"], format="mjd", scale="tdb")
pos, vel = get_body_barycentric_posvel("sun", epoch)
initial = (
    np.array(orbit["state"])
    + np.r_[pos.xyz.to_value(u.au), vel.xyz.to_value(u.au / u.day)]
)
future = Time(
    [
        f"2027-{day}T{hour}:00:00"
        for day in ("07-15", "08-15", "09-15", "10-15")
        for hour in ("10", "11")
    ],
    scale="utc",
)
future_obs = (
    (get_body_barycentric("earth", future).xyz + site.get_gcrs(future).cartesian.xyz)
    .to_value(u.au)
    .T
)
dt = (times.tdb - epoch).to_value(u.day)
dt_future = (future.tdb - epoch).to_value(u.day)
grid = np.arange(np.floor(dt.min()) - 2, np.ceil(dt_future.max()) + 2, 0.5)
gm = {
    "sun": 132712440041.279419,
    "mercury": 22031.87,
    "venus": 324858.592,
    "earth": 398600.435507,
    "moon": 4902.800118,
    "mars": 42828.375816,
    "jupiter": 126712764.10,
    "saturn": 37940584.8418,
    "uranus": 5794556.4,
    "neptune": 6836527.10058,
}
mu = np.array(list(gm.values())) * 86400**2 / u.au.to(u.km) ** 3
bodies = CubicSpline(
    grid,
    np.stack(
        [
            get_body_barycentric(k, epoch + grid * u.day).xyz.to_value(u.au).T
            for k in gm
        ],
        axis=1,
    ),
)


def gravity(t, state):
    v = bodies(t) - state[:3]
    return np.r_[state[3:], mu @ (v / np.linalg.norm(v, axis=1)[:, None] ** 3)]


def directions(state, dt=dt, obs=obs):
    ray = np.zeros_like(obs)
    for mask, end in [(dt < 0.5, dt.min() - 1), (dt >= 0.5, dt.max() + 1)]:
        if not mask.any():
            continue
        path = solve_ivp(
            gravity,
            (0, end),
            state,
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            dense_output=True,
        )
        assert path.success
        emit = dt[mask]
        for _ in range(4):
            ray[mask] = path.sol(emit)[:3].T - obs[mask]
            emit = dt[mask] - np.linalg.norm(ray[mask], axis=1) / 173.14463267424
    return ray / np.linalg.norm(ray, axis=1)[:, None]


ray = directions(initial)
ra, dec = np.deg2rad([[float(r[k]) for r in rows] for k in ("ra_deg", "dec_deg")])
unit = np.c_[np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
errors = (
    np.linalg.norm(ray / np.linalg.norm(ray, axis=1)[:, None] - unit, axis=1)
    * 206264.806247
)
print(
    "Barycentric check: %d positions, RMS %.4f arcsec, maximum %.4f arcsec"
    % (len(rows), np.sqrt(np.mean(errors**2)), max(errors))
)
assert np.sqrt(np.mean(errors**2)) < 0.17 and max(errors) < 0.46

import hashlib

for line in Path("SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ", 1)
    if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
        raise ValueError(name)
import subprocess, sys

subprocess.run([sys.executable, "timing.py"], check=True)

from check_tables import check as check_exports
check_exports()
