# From individual Subaru images to 25 sky positions

Can a reader recover the measured centers without the final orbit or the published positions? The short replay fits each image independently at a saved search location. The longer replay starts from the archive. Both condition on the original choices of images and search locations. Neither repeats the search across the sky.

## Start with the supplied pixels

Install the [requirements](requirements.txt) and run from the repository root.

```sh
python measure.py --controls > replay.csv
python measure.py --controls --check > checked.csv
python refit.py
```

The first command needs only [measure.py](measure.py), [profiles.py](profiles.py), [search starts](data/starts.csv) and [image patches](data/stamps.npz). The second reads the published answers **after** measuring, checks all 25 visits within 0.001″ and compares control counts. That tolerance checks numerical replay. Real position errors are much larger.

The [results](data/measurements.csv) use UTC exposure midpoints, RA and Dec in degrees on the HSC PDR3 sky solution at Subaru (T09). [HSC processing](https://hsc-release.mtk.nao.ac.jp/doc/index.php/processing__pdr3/) used Pan-STARRS DR2 tied to Gaia DR1. Match by visit to the [frame index](data/exposures.csv) for filter, duration and source. The ten original COIAS positions enter the orbit separately.

## Rebuild the patches from Subaru

Request individual warps from the [HSC PDR3 cutout service](https://hsc-release.mtk.nao.ac.jp/das_cutout/pdr3/) with the image, mask and variance planes. Submit each list separately, preserving the header and row order. Keep the tar contents intact. Use the local filenames below for the four bundles. The other two lists in the repository cover the reported observations and alternate processing.

| Request | Local name | Use |
|---|---|---|
| [extra](archive/extra.txt) | arch-261214-231718.tar | August 2015, pdr3_dud_rev |
| [season](archive/season.txt) | arch-261214-232552.tar | August and September 2016 |
| [cross](archive/cross.txt) | arch-261214-232908.tar | September and October 2014 |
| [later](archive/later.txt) | arch-261214-233152.tar | June 2017 |

```sh
python prepare.py DIRECTORY_WITH_ARCHIVES rebuilt.npz
python measure.py rebuilt.npz --check --controls > rebuilt.csv
```

[Preparation](prepare.py) checks the target FITS hashes and times. A new packaging run can change FITS bytes. If a hash differs, compare the visit, detector footprint, processing release and calibration before treating the new reduction as equivalent. Use the supplied patches for an exact numerical replay.

The code converts DATE-AVG from the header time system through UTC MJD. It scales flux to a zero point of 25 and rejects nonpositive variance and flagged pixels except detection flags and, outside August 2016, NOT_DEBLENDED. The 71 × 71 arrays retain the original grid at 0.168″ per pixel. Each key is a visit number. Keys prefixed with wcs, time, refs and width give the sky transform, timestamp, reference visits and Gaussian sigma in pixels.

## How the search influenced the fit

The starts are zero-based x and y in the requested warps. They include choices made after inspecting light in the search area. For September 2014 and September 2016 the search selected offsets on the images. The August 2015 prediction included that night in an earlier fit. October 2014 and June 2017 use predictions from a shorter arc. August 2016 uses a saved forecast. Extra August rows support image preparation only. Off-field predictions for reference dates exclude no local stars.

| UTC date | Treatment |
|---|---|
| 2014 Sep 22, Oct 1 and 2017 Jun 24, 27 | Subtract a median of other dates. Fit with the original per-visit width, at least one pixel. The seeing values are the last available detector values in the original HSC frame export for each visit. The listed seeing CCD need not contain the target. |
| 2015 Aug 8 | Subtract the median reference and use a two-pixel sigma for the 900-second exposures. Trailing can bias this symmetric fit. |
| 2016 Aug 1 | Estimate stellar widths, match the blur of science and reference images, then subtract the median reference. Fit a Gaussian and tilted background with robust loss within five pixels per axis. |
| 2016 Sep 5 | Fit directly with sigma 1.3 pixels and a constant background. |

Except on August 1, the Gaussian has nonnegative flux and a three-pixel bound per axis. The table gives the total shift in arcseconds, fitted flux, and whether both axes landed at least 0.02 pixels inside the bounds. The June 2017 dates share reference images. Fits on the same night can share subtraction and calibration errors.

## What did the artificial sources reveal?

At offsets of ±12 and ±23 pixels on each axis I repeated each fit on nearby sky, then added a Gaussian at the fitted brightness with a known displacement of 0.75 and 1.25 pixels per axis in the direction of the offset. Four masked trials could not be evaluated. Among 396 usable placements, 345 gave a positive interior fit within 0.3″. At 11 locations the original sky fit was already as bright as the target. These are overlapping local trials at selected positions. They do not measure a false discovery rate.

The table gives counts and the median radial error among positive interior recoveries. This conditional error omits failed fits and shared calibration errors. Treat it as a sensitivity diagnostic only. The artificial sources share the fitted profile and enter after image subtraction, which can make recovery easier than for a real moving object.

| Visit | Within 0.3″ | Median error among positive interior fits |
|---|---:|---:|
| 9650 | 5/16 | 0.281″ |
| 81066 | 6/16 | 0.309″ |
| 81082 | 4/16 | 0.380″ |

These three exposures had less than 50% recovery by that rule. I chose this cutoff after inspection. [Refitting](refit.py) the other 32 gives 0.135″ RMS on those positions and predicts the omitted three to 0.276″ RMS. The July to October 2027 forecasts shift by 0.14–0.19″. Compare the much larger [season omission shifts](FOLLOWUP.md). The original 35-position solution and 25-position filing remain unchanged.
