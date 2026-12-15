"""Image profile fits used for the seven nights. Pixel coordinates are zero based."""

import numpy as np
from scipy.ndimage import maximum_filter, gaussian_filter
from scipy.optimize import least_squares

PIXEL_SCALE = 0.168
Y, X = np.mgrid[-7:8, -7:8]


def scatter(values, axis=None):
    center = np.nanmedian(values, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(abs(values - center), axis=axis)


def empirical_width(data, forecast, seeing):
    use = np.isfinite(data)
    fill = np.where(use, data, 0.0)
    high_pass = gaussian_filter(fill, 1) - gaussian_filter(fill, 6)
    maxima = np.argwhere(
        (high_pass == maximum_filter(high_pass, size=13))
        & (high_pass > 12 * scatter(high_pass[use]))
    )
    if len(maxima):
        values = high_pass[tuple(maxima.T)]
        order = np.argsort(values)[::-1]
    else:
        order = []
    widths = []
    for j in order:
        y, x = maxima[j]
        if np.linalg.norm([x - forecast[0], y - forecast[1]]) < 20:
            continue
        if not (10 < y < data.shape[0] - 10 and 10 < x < data.shape[1] - 10):
            continue
        img = data[y - 7 : y + 8, x - 7 : x + 8]
        if not np.isfinite(img).all():
            continue
        b = np.median(img)
        peak = img[7, 7] - b
        if peak <= 0:
            continue
        img = (img - b) / peak

        def err(z):
            dx, dy, sx, sy, amp, b0, bx, by = z
            radial = (X - dx) ** 2 / sx**2 + (Y - dy) ** 2 / sy**2
            return (np.exp(-0.5 * radial) * amp + b0 + bx * X + by * Y - img).ravel()

        fit = least_squares(
            err,
            [0, 0, 1.6, 1.6, 1, 0, 0, 0],
            loss="soft_l1",
            f_scale=0.04,
            bounds=(
                [-1.4, -1.4, 0.65, 0.65, 0.15, -0.8, -0.15, -0.15],
                [1.4, 1.4, 4.8, 4.8, 3, 0.8, 0.15, 0.15],
            ),
            max_nfev=24,
        )
        dx, dy, sx, sy, amp, *_ = fit.x
        resid = np.sqrt(np.mean(fit.fun**2))
        if resid < 0.14 and max(sx, sy) / min(sx, sy) < 1.5 and np.hypot(dx, dy) < 1.3:
            widths.append(float(np.sqrt(sx * sy)))
        if len(widths) >= 18:
            break
    fallback = float(seeing / 0.3956 if seeing else 2)
    return float(np.median(widths)) if len(widths) >= 4 else fallback, len(widths)


def blur(image, sigma):
    ok = np.isfinite(image)
    if sigma <= 0.05:
        return image.copy()
    support = gaussian_filter(ok.astype(float), sigma)
    work = gaussian_filter(np.where(ok, image, 0), sigma)
    return np.where(support >= 0.975, work / np.maximum(support, 0.01), np.nan)


def centroid(image, target, xy):
    nearest = np.rint(xy).astype(int)
    x, y = nearest
    if not (8 <= x < image.shape[1] - 8 and 8 <= y < image.shape[0] - 8):
        return None
    stamp = image[y - 7 : y + 8, x - 7 : x + 8]
    okay = np.isfinite(stamp)
    if okay.sum() < 165:
        return None
    xx, yy = X[okay], Y[okay]
    values = stamp[okay]
    dx, dy = xy - nearest

    def err(params):
        a, b, f, c, g, h = params
        kernel = np.exp(-0.5 * ((xx - a) ** 2 + (yy - b) ** 2) / target**2) / (
            2 * np.pi * target**2
        )
        return kernel * f + c + g * xx + h * yy - values

    fit = least_squares(
        err,
        [dx, dy, 1, np.nanmedian(values), 0, 0],
        bounds=(
            [dx - 5, dy - 5, -30, -np.inf, -np.inf, -np.inf],
            [dx + 5, dy + 5, 30, np.inf, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=max(0.002, scatter(values)),
        max_nfev=55,
    )
    center = nearest + fit.x[:2]
    return dict(
        xy=center.tolist(),
        offset_arcsec=((center - xy) * PIXEL_SCALE).tolist(),
        flux_mag25=float(fit.x[2]),
        rms=float(np.sqrt(np.mean(fit.fun**2))),
        within=float(np.max(abs(center - xy))) < 4.98,
    )


def stack_fit(img, p, width=2.0):
    x0, y0 = np.rint(p).astype(int)
    cut = img[y0 - 10 : y0 + 11, x0 - 10 : x0 + 11]
    y, x = np.mgrid[-10:11, -10:11]
    x = x + x0 - p[0]
    y = y + y0 - p[1]
    ok = (np.hypot(x, y) < 9) & np.isfinite(cut)

    def diff(q):
        dx, dy, flux, bkg = q
        return (
            bkg
            + flux
            * np.exp(-((x - dx) ** 2 + (y - dy) ** 2) / (2 * width**2))
            / (2 * np.pi * width**2)
            - cut
        )[ok]

    res = least_squares(diff, [0, 0, 1, 0], bounds=([-3, -3, 0, -1], [3, 3, 10, 1]))
    return res.x
