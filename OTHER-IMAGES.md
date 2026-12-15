# Do images from Chile extend the Subaru orbit?

**No date here qualifies.** At the predicted position, the light in the 2024 DECam sequence scores almost exactly as well at a stationary point. The 2015 OmegaCAM r images show a modest excess that cannot establish motion. Treat both as searches with inadequate evidence. No position from these images enters the orbit or the submission.

[Subsequent checks](extension/README.md) include additional 2013 and 2016 DECam exposures, WFI in 2014 and a wider test of the OmegaCAM field.

## Blanco DECam

[Detector intersections](other/detectors.csv) · [Forecasts and archive keys](other/decam.json) · [Measured fluxes and controls](other/flux.json)

Of the 24 exposures checked at detector level, 13 contain the nominal position. I measured all 13. The largest individual score at the nominal forecast is 2.04 in exposure 1320865. The deepest estimated single-image i limit is about 23.20 at five times the local scatter. The original COIAS i measurements are 24.8–25.4. Check the individual measurements and stacks with `python flux.py`.

| UTC date | i exposures | Predicted path | Fixed mean position | Reversed path | Translated paths scoring at least as high as the prediction |
|---|---:|---:|---:|---:|---:|
| 2024 Aug 24 | 4 | 2.998 | 2.991 | 1.995 | 13/420 |
| 2025 Nov 8 | 2 | −0.005 | 0.013 | 0.031 | 199/399 |

To repeat from NOIRLab images, read the md5 archive key for each exposure and request `https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus={index}`. The exposure/index pairs are 476913/40, 486115/45, 565683/17, 565686/17, 577360/37, 1251356/13, 1256906/2, 1320864/41, 1320865/23, 1320885/59, 1320886/4, 1432885/27 and 1432886/49. Save files as EXPOSURE-CHIP.fits.fz (for example 577360-N7.fits.fz). In a scratch copy run `python flux.py DIRECTORY/*.fits.fz` on these files alone. Use exposure ID, detector name and celestial coordinates to check a changed reduction before comparing fluxes. See the [NOIRLab archive](https://astroarchive.noirlab.edu/api/docs/) and the proposal IDs in the forecast table for provenance.

I subtract a background smoothed with four times the Gaussian stellar width from the image smoothed with that width. A unit-flux Gaussian sets the response. The header supplies the stellar width and photometric zero point. I reject neighborhoods of zero or nonfinite pixels, without separate weight and defect planes. The nearby maximum within 1.5″ in the table is exploratory. I use only the value at the prediction for the quoted scores.

For each exposure I estimate the median and scaled median absolute deviation on an eight-pixel grid extending ±80 pixels on each axis, excluding radii below 20 pixels. For a given night and band, convert to common flux units, subtract the local median and combine with inverse variance weights. Repeat at the same grid offsets on each detector. These offsets approximate parallel tracks and can sample overlapping light. Neither the controls nor the Gaussian noise model captures all calibration and registration errors. The forecast itself can miss a real source after years of extrapolation.

## VST OmegaCAM

[Exposure times](other/omega.json) · [Measured samples, calibration, CCD hashes](other/sequences.json) · [Original six-frame analysis](CHALLENGE.md)

Run `python sequence.py` to verify the positions and stack saved samples. To remeasure, use a scratch checkout and an empty output location by moving `other/sequences.json` aside first. Run `python sequence.py DIRECTORY` with the CCDs named by dataset ID as described in [the image test](CHALLENGE.md). This script resumes previously measured datasets. It compares the predicted path to a fixed point at the band sequence's mean and the same predictions in reverse order. The r exposures and one i frame overlap the initial replay and must only be counted once.

Star matching uses the supplied Pan-STARRS subset. For g, use r-band magnitude errors for the quality screen because this extract lacks g errors. For u, the g catalog serves as a proxy for registration and relative weights. No calibrated u magnitude follows from that comparison. The [sampled positions and controls](other/sequences.json) preserve these choices. The i, g and u observations are from November 6, 2015 UTC. The r observations are from November 7.

| Band | Frames | Predicted path | Fixed | Reversed | Parallel paths at least as high |
|---|---:|---:|---:|---:|---:|
| u | 4 | −1.131 | −1.337 | −1.578 | 185/225 |
| g | 5 | 1.938 | 2.162 | 2.269 | 14/225 |
| i | 5 | 1.274 | 1.066 | 0.860 | 28/225 |
| r | 5 | 3.779 | 3.129 | 1.741 | 5/225 |

Each score divides a weighted sum of background-subtracted flux by its modeled noise. Treat the scores as relative scales. Raw instrumental effects, stationary sources and the earlier searches of the same fields preclude a simple probability interpretation. A calibrated reduction with injected moving sources and independent image registration would test sensitivity.
