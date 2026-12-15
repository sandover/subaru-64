# How to challenge the association

## Start from the observations

[Original records](astrometry/original.obs) · [10 COIAS positions](astrometry/original.psv) · [25 additional positions](astrometry/additional.psv) · [All 35](astrometry/primary.psv)

For an independent orbit calculation, read the primary table as pipe-separated text. Run `python check_tables.py` to compare times, station codes and angles with the fit inputs and original 80-column records. These pipe-separated ADES analysis files use a single local grouping label, S64test, and give UTC, decimal degrees and station T09. UNK leaves the reference catalog unspecified. The files omit submission metadata and per-observation weights. Do not add the component tables to the primary file. [export.py](export.py) writes them from [positions.csv](data/positions.csv). The original MPC records preserve the report identifiers and magnitudes.

**Independent format check.** I parsed each file in `astrometry/*.psv` with Project Pluto’s [adestest](https://github.com/Bill-Gray/lunar/tree/110ab53d46e3e5f1952318360e7bb01cb4884674). From that source tree, run `make adestest`, then pass one PSV file to the executable. Observation counts, labels and stations matched. Times agreed within one millisecond and coordinates within 0.000000011 degrees after conversion. This checks the reader. An independent orbit solution would also test the dynamics and weighting.

## Remeasure the source

[Measurement instructions and sensitivity tests](MEASUREMENTS.md) · [Per-exposure results](data/measurements.csv). The fitting images and the display maps serve different purposes. Use the former for astrometry. The figures below center the field using published coordinates.

## Inspect the pixels

[All ten nights](figures/nights.png) · [Frame index](data/exposures.csv) · [Archive checksums](data/archives.json)

Subaru Telescope / NAOJ and the HSC Collaboration supplied the images. Use the [HSC PDR3 cutout service](https://hsc-release.mtk.nao.ac.jp/das_cutout/pdr3/) with individual warps, masks and variance. The six request lists in [archive](archive/) correspond in timestamp order to photos, extra, season, cross, later and reductions. Use pdr3_dud_rev for the first two. The last list covers alternate reductions. The displayed fields use the PDR3 members in the frame index.

Match each visit to its field. Visit 119342 appears in multiple cutouts. Only the indexed 9950 field in archive 233152 covers the June 27 target among those PDR3 copies. A regenerated package may change names or bytes. Verify the visit, sky footprint, processing version and time before comparing new files.

Run these in a scratch copy. Extraction expects the original archive names and checks each FITS member against its SHA-256 digest. The remaining steps use the included [sky maps](data/sky.npz).

```sh
python extract.py DIRECTORY_WITH_ARCHIVES
python gallery.py
python timing.py
```

The display uses a fixed sky center per night, north up and east left, 0.168″ per pixel. I reject nonpositive variance and flagged pixels except detections and NOT_DEBLENDED, smooth with a Gaussian of width 1.15 pixels and reject locations with less than 97% mask support. I subtract the median and divide by 1.4826 times the median absolute deviation. White gaps can indicate missing pixels. The circles use measured centers. Readers should fit the original pixels to check the astrometry independently.

## Could unrelated light mimic a trail?

On September 22 I sampled every measured position in every frame. The chronological assignment had the highest summed score of all 720 orders. The same images helped determine those centers, so the rank cannot supply a probability of discovery.

For [nearby tracks](data/controls.csv) I shifted the measured path by multiples of nine pixels out to ±54 pixels per axis, excluding offsets within 14 pixels. I compared median signal across exposures, requiring usable pixels in every frame. No comparison reached the target among 121 on September 22, 2014. Five of 151 did on August 8, 2015. Masking prevents a complete July 23, 2015 comparison. A missing score gives no evidence either way. These checks condition on selected paths and omit the original search over dates and orbits.

## Refit the trajectory

The [reference solution](data/adopted.json) gives a heliocentric position and velocity in au and au/day at MJD 57215.53521692465 TDB. The [check](verify.py) converts to barycentric coordinates, integrates gravity from the Sun, planets and Moon using Astropy's built-in ephemerides, corrects for light time and accounts for Subaru's location. [refit.py](refit.py) adjusts all six components with equal weight on each east and north residual. The full fit supplies the starting point for each omission. The [original tests](data/stability.json) include individual nights as well as seasons.

## Check prior reports

On December 14, 2026, the [MPC response](identity/current.json) listed all ten original measurements as isolated. The [isolated observation search](identity/isolated.json) screened 8,802,829 eligible optical records and found no additional report within 32″. The [catalog comparison](identity/comparison.json) started with 1,599,614 bound MPCORB orbits and 52,951 Distant and Unusual entries. It integrated 114 finalists. The best full-path finalist, 2015 OS209, missed every measurement by at least 1,109″. See also [other surveys](identity/other-lists.json) and [same-time reports](identity/same-times.json). These files preserve the comparison results. The offline replay does not rerun the catalog searches. Incomplete catalogs, private submissions and poorly constrained trajectories leave prior identification open.
