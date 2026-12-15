"""Omit all 2017 data and August 8, 2015 as a joint stress test."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from refit import rows, residual, jac, directions, initial, scale, dt_future, future_obs, sky

days = sorted(set(r["utc"][:10] for r in rows))
outputs = []
for missing in [
    ["2017-06-24","2017-06-27"],
    ["2015-08-08","2017-06-24","2017-06-27"],
    ["2015-07-23","2015-08-08","2017-06-24","2017-06-27"],
]:
    keep = np.asarray([r["utc"][:10] not in missing for r in rows])
    result = least_squares(lambda q: residual(q)[keep].ravel(),
                           np.zeros(6),jac=lambda q: jac(q)[keep].reshape(-1,6),
                           max_nfev=30,ftol=1e-7)
    assert result.success
    delta = np.linalg.norm(residual(result.x),axis=1)
    err = {}
    for d in missing:
        on_date = np.array([r["utc"].startswith(d) for r in rows])
        err[d] = round(float(np.mean(delta[on_date]**2)**.5),4)
    shift = directions(initial+result.x*scale,dt_future,future_obs)-sky
    outputs.append(dict(positions=int(sum(keep)),held_rms_arcsec=err,
                   retained_rms_arcsec=round(float(np.mean(delta[keep]**2)**.5),4),
                   september_2027_shift_arcsec=round(float(np.linalg.norm(shift[4])*206264.806247),3)))
print(json.dumps(outputs,indent=2))
Path("data/sensitivity.json").write_text(json.dumps(outputs,indent=2)+"\n")
