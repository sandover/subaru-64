"""Independently check the saved DECam and WFI directions from the 35-position orbit."""
from pathlib import Path
import contextlib
import json
import sys

from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path("..").resolve()))
with contextlib.chdir(".."):
    import verify as orbit


from scipy.integrate import solve_ivp
MU = 0.0002959122082855911
LIGHT_SPEED = 173.14463267
# JPL DE440 GM ratios, https://ssd.jpl.nasa.gov/astro_par.html
gm = dict(mercury=22031.868551, venus=324858.592, earth=398600.435507,
          moon=4902.800118, mars=42828.375816, jupiter=126712764.10,
          saturn=37940584.8418, uranus=5794556.4, neptune=6836527.10058)
masses = MU * np.array(list(gm.values())) / 132712440041.279419


def inverse_square(r):
    return r / np.linalg.norm(r, axis=-1, keepdims=True)**3


def integrator(epoch, dt, observer, step, legacy=False):
    start_day = min(-1, int(np.floor(min(dt))) - 1)
    grid = np.arange(start_day - 1, (max(dt) if legacy else max(0,max(dt))) + 2, step)
    times = Time(epoch + grid, format='mjd', scale='tdb')
    sun = get_body_barycentric('sun', times)
    planets = CubicSpline(grid, np.stack([
        (get_body_barycentric(p, times) - sun).xyz.to_value('au').T for p in gm
    ], axis=1))

    def derivative(t, state):
        r = state[:3]
        p = planets(t)
        # Heliocentric coordinates require subtracting the Sun's acceleration.
        force = masses @ (inverse_square(p - r) - inverse_square(p))
        return np.concatenate((state[3:], force - MU * inverse_square(r)))

    def predict(state):
        def solve(x, y, initial):
            s = solve_ivp(derivative, (x, y), initial, method='DOP853',
                          rtol=1e-12, atol=1e-14, dense_output=True)
            assert s.success
            return s

        start = solve(0, start_day, state).y[:, -1]
        path = solve(start_day, dt.max()+1, start).sol
        emission = dt
        for _ in range(4):
            ray = path(emission)[:3].T - observer
            length = np.linalg.norm(ray, axis=1, keepdims=True)
            emission = dt - length[:, 0]/LIGHT_SPEED
        return ray / length
    return predict




def check(times, station, saved, wfi=False):
    obs = (get_body_barycentric("earth", times).xyz
           + station.get_gcrs(times).cartesian.xyz).to_value(u.au).T
    delta = (times.tdb - orbit.epoch).to_value(u.day)
    # The standard observer grid starts in 2014. Cover the earlier images too.
    grid = np.arange(np.floor(delta.min())-2, max(2, np.ceil(delta.max())+2), .5)
    orbit.bodies = CubicSpline(grid, np.stack([
        get_body_barycentric(body, orbit.epoch+grid*u.day).xyz.to_value(u.au).T
        for body in orbit.gm], axis=1))
    x,y,z = orbit.directions(orbit.initial, delta, obs).T
    pos = np.c_[np.rad2deg(np.arctan2(y,x))%360, np.rad2deg(np.arcsin(z))]
    miss = np.linalg.norm(pos-saved,axis=1)*3600
    print(len(times),"positions, max coordinate difference in arcsec",max(miss))
    helio = obs - get_body_barycentric("sun",times).xyz.to_value(u.au).T
    for legacy in [True,False]:
        x,y,z = integrator(orbit.epoch.mjd,delta,helio,1,legacy)(np.asarray(orbit.orbit['state'])).T
        model = np.c_[np.rad2deg(np.arctan2(y,x))%360,np.rad2deg(np.arcsin(z))]
        print(legacy, "max vs archived",max(np.linalg.norm(model-saved,axis=1))*3600,
              "max vs barycentric",max(np.linalg.norm(model-pos,axis=1))*3600)
        if legacy:
            assert max(np.linalg.norm(model-saved,axis=1))*3600 < .001
        else:
            assert max(np.linalg.norm(model-pos,axis=1))*3600 < .01
    if wfi:
        updated = json.loads(Path("alternate.json").read_text())
        np.testing.assert_allclose(pos.reshape(-1,3,2),
                                   [r["start_mid_end_deg"] for r in updated],
                                   rtol=0, atol=.0000001)


decam = json.loads(Path("approximate.json").read_text()) + [
    r for r in json.loads(Path("../other/decam.json").read_text())
    if 565672 <= r["expnum"] <= 565692]
assert len(decam)==27
times = Time([r["utc_start"] for r in decam])+np.array([r["exptime"] for r in decam])*u.s/2
check(times, EarthLocation.from_geodetic(-70.8065,-30.169,2200), [r["forecast_deg"] for r in decam])
wfi = json.loads(Path("wfi.json").read_text())
times = Time([float(r["mjd_obs"])+float(r["exposure"])*phase/86400
              for r in wfi for phase in [0,.5,1]], format="mjd",scale="utc")
check(times, EarthLocation.from_geodetic(-70.7346,-29.2543,2335),
      np.array([r["start_mid_end_deg"] for r in wfi]).reshape(-1,2),True)
