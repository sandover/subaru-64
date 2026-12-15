"""Compare equally adjustable moving and stationary paths in local sky patches."""
import numpy as np
from scipy.ndimage import map_coordinates


def contrast(date, frames, xy, offsets):
    # Both models optimize over the same grid of 49 offsets (one half arcsecond).
    grid = np.array([(i, j) for i in range(-3, 4) for j in range(-3, 4)])
    trial = (offsets[:, None, :] + grid).transpose(2, 0, 1)[::-1]

    def score(path):
        sampled = [map_coordinates(image, trial + p[::-1, None, None],
                                   order=1, cval=np.nan)
                   for image, p in zip(frames, path, strict=True)]
        return np.max(np.median(sampled, axis=0), axis=1)

    moving = score(xy)
    fixed = score(np.broadcast_to(xy.mean(0), xy.shape))
    delta = moving - fixed
    valid = np.isfinite(delta)
    if not valid[0]:
        return [date, "masked"] + [""] * 5
    control = valid.copy()
    control[0] = False
    return [date, *(round(float(s[0]), 3) for s in (moving, fixed, delta)),
            sum(moving[control] >= moving[0]), sum(delta[control] >= delta[0]), sum(control)]
