# Subaru 64 · Reproduce the ten-night fit

[Return to the evidence](README.md)

## Check the saved evidence

From the repository root, use Python 3.13. Installing the [requirements](requirements.txt) needs network access. The verification runs offline.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

Expect 35 positions and 0.1519″ RMS for the saved orbit. The 25 additional measurements are already included.

## Rebuild the measurements

Use a clean copy. The image replay uses [saved patches](MEASUREMENTS.md).

```sh
python measure.py --check --controls > replay.csv
python refit.py
python gallery.py
```

Allow about a minute after setup. Expect 35 positions, 0.1519″ RMS when checking the saved orbit, and 0.1517″ after the new fit. [Rebuild the figures and inspect the input data](REVIEW.md). If you find an earlier identification or a discrepancy, please open an issue with the visit or report IDs.

## Reports and submission

The [Minor Planet Center](identity/current.json) still listed the original reports as isolated on December 14. I found [no matching published orbit](REVIEW.md#check-prior-reports). On December 15, 2026 at 00:10 UTC, the MPC acknowledged receipt of my 25 additional measurements under BH64HSC (station T09). I requested review of the proposed linkage. Confirmation and discovery credit remain open. Another team may already know the object. Subaru 64 is a working label.

## Measurement limits

**Could stationary light explain the returns?** [Tests across four seasons and other telescopes](CHALLENGE.md) show that a stationary source nearly ties the predicted motion on August 8 and June 24 and narrowly wins on June 27 in one test. [DECam and OmegaCAM image checks](OTHER-IMAGES.md) add no secure night.

**Try the measurement yourself.** [Rebuild the 25 positions from individual image patches](MEASUREMENTS.md) without using the final orbit as an answer key. The search used earlier estimates of the path. Three faint exposures proved particularly sensitive to background light. Omitting them shifted the September 2027 forecast by 0.16″. A new season remains the best test.

I already knew the positions when I chose the tests. They measure internal consistency. The original search tried many possible paths. [Timing and nearby-sky checks](REVIEW.md#could-unrelated-light-mimic-a-trail) probe specific alternatives. An independent observation in another season would give a stronger test.

The [nominal orbit](data/stability.json) takes about 570 years around the Sun, ranging from about 33 to 104 au. Its inclination is about 9°. The measurements span less than 1% of that orbit. They leave the object's size and physical nature open.

## Other telescopes

[Checks in Chile, 2013–2016](extension/README.md) add 29 new image measurements and a wider test of light in OmegaCAM images. No independent date survives. The WFI analysis includes a correction to an early forecast. The Subaru fit and filing are unchanged.

## Rebuild the figure

The [figure script](guide/plot.py) reads [the exposure-order scores](data/orders.csv). It selects the three-pixel radius and subtracts the fixed score from the chronological score on each usable night.

```sh
python -I guide/plot.py /tmp/review.png
```
