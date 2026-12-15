# Can stationary light explain the proposed returns?

**Motion stands out on several nights. June 24, 2017 and August 8, 2015 are much less decisive.** All tests below are retrospective. They use the same images that helped select the association. No additional date enters the fit.

## Predict a whole year, then measure the light

Run `python season_tests.py` from the repository root. This runs the orbit checks, refits the other three years and samples the [saved Subaru sky maps](data/sky.npz) at the omitted year's predicted locations. The full fit supplies the starting state. The measured centers register the maps. There is no adjustment to the location in the [first test](data/season-tests.csv).

For each night take the median of the smoothed intensity scores defined in [the review](REVIEW.md). Compare the predicted sequence to 160 parallel translations on the same nine-pixel grid as the original controls, to each point held still, to the mean position held still, and to every rearrangement of the times. Require finite samples in every frame. Count ties against the proposed track. The scores are in units of local background scatter. They cannot be read as Gaussian significances.

Nine nights have usable samples. On each, the prediction beats the reverse order and the best of those fixed points. On September 22, 2014, one of 719 other orders ties or beats the prediction. The original [timing test](timing.py) instead sums scores at fitted positions. The two rankings answer different questions. July 23 is masked.

### Give both models room to move

A stationary source could lie between samples. In a [second test](contrast.py), chosen after inspecting the first, optimize a common two-dimensional offset separately for each model over a seven-by-seven pixel grid (±0.504″ per axis). Center the stationary grid at the nightly mean forecast. Apply exactly the same optimization at each translated control. Drop comparisons with any missing grid sample. The [results](data/contrast.csv) include all ten nights.

| UTC night | Moving | Stationary | Controls with as large a moving advantage |
|---|---:|---:|---:|
| 2014 Oct 1 | 3.06 | 1.84 | 0/139 |
| 2015 Aug 8 | 3.90 | 3.72 | 42/140 |
| 2016 Aug 1 | 3.50 | 0.72 | 0/95 |
| 2017 Jun 24 | 4.74 | 4.61 | 40/156 |
| 2017 Jun 27 | 5.44 | 5.00 | 10/160 |

The June pairs have little motion within a night. A close tie on one night does not address the larger displacement between nights. Compare the [June search](other/june.json), [2014 measurements](other/verify14.json), [2017 measurements](other/verify17.json) and [alternate reductions](other/alternates.json). These are saved intermediate results. Repeated reductions share photons. For both tests, neighboring offsets share pixels, some nights share reference data and the original search considered many possible paths. These ranks give no global false-positive probability. An end-to-end replay on unrelated fields and independent astrometry would address different risks.

## A different telescope in November 2015

ESO VST OmegaCAM, program 096.B-0501(B), observed DEEP2328. Five r images on November 7 give **3.78** at the four-season prediction versus **3.13** at its fixed mean. Five of 225 translated moving paths score at least as high. The alternating subsets score 3.22 and 2.05. The previous night's single i pilot gives 0.89. The motion spans only about 0.57″. The images do not establish another night. An [earlier exploratory search](other/orbit-stack.json) used these same images.

Run `python omega.py` to recompute the Paranal predictions and combine [saved flux samples](other/samples.json). For a full replay in a scratch checkout, retrieve the six entries with hashes from [the exposure list](other/omega.json) at `https://dataportal.eso.org/dataPortal/file/{dp_id}`. Name each file with that ID and a FITS suffix. Run `python omega.py DIRECTORY`. The hashes describe the extracted primary header plus compressed CCD 92 extension. Full downloads have different hashes.

The code registers CCD 92 to the supplied [Pan-STARRS reference stars](other/stars.csv), estimates stellar widths, subtracts a broad Gaussian smooth from a narrower one and calibrates with stars. It uses raw images without a full instrument reduction. At each prediction, sample 45 angles at radii 30, 46, 61, 79 and 103 pixels. Subtract the median and weight by inverse variance from the scaled median absolute deviation. The reported score divides the weighted sum by the square root of the sum of weights. For the i pilot the fixed comparison uses the next night's mean location. [The extended analysis](OTHER-IMAGES.md) tests additional exposures. An independent calibrated reduction would check instrumental effects. [ESO archive](https://archive.eso.org/) · [Pan-STARRS](https://catalogs.mast.stsci.edu/panstarrs/)

## Coverage without a recovery

* [DECam candidates](other/decam.json) include 56 pointings within 1.21° among 102,654 screened exposures and eleven additional i-band checks. Run `python decam.py` to apply [saved detector geometry](other/wcs.json.gz) to the saved forecasts. [Positive margins](other/detectors.csv) indicate nominal coverage only. For original headers use `https://astroarchive.noirlab.edu/api/header/{md5}/?format=json`. Exposure 476913 covers the path on N10 and 577360 on N7. [All 13 nominal intersections now have pixel tests](OTHER-IMAGES.md). The request for 477707 timed out. The [21-image analysis](extension/README.md) now includes 19 more detector checks directly from the images. It leaves 24 of these 67 without a check at that stage. Three saved pixel checks appear under `pixels`.
* The eleven additional exposures have eight nominal intersections. The best individual header estimate is i ≈ 23.21, brighter than the original i = 24.8–25.4 reports. The approximation assumes white noise and a circular Gaussian. See the supplemental NOIRLab queries for [2012](other/noirlab-deep-2012-query.json), [2026](other/noirlab-query.json), and shorter exposures [west](other/noirlab-short-query.json) and [east](other/noirlab-short-east-query.json). [NOIRLab archive](https://astroarchive.noirlab.edu/api/docs/)
* [Pointing inventory](other/four-season.json) records additional screens including Hubble, Webb and Roman. A 2026 CFHT MegaPrime pilot found no overlap in 357 mosaic footprints. These are coverage checks only. They cannot rule out other archives, unpublished identifications or an additional detection elsewhere.

## How much does local peak selection matter?

**Stationary light narrowly wins on June 27 under a different score.** On both June dates a single pair of exposures has little power to resolve motion. The current test gives the stationary model 4.859 against 4.830 moving on June 27. On June 24 the moving score is 4.354 against 4.285 fixed. The earlier median comparison gave motion a slight edge on both nights. Treat these as positions consistent with the longer orbit. Alone they provide weak evidence of motion.

Run `python order_tests.py` to repeat the orbit fits and [all time orders](data/orders.csv). After inspecting the first tests, I chose to let each order search a square with a half-width of 3, 9 or 18 pixels (0.50″, 1.51″ or 3.02″ per axis). For each shift, average the sampled scores after clipping individual values to ±5. Retain a shift only if every frame has finite data at every predicted point and the mean position. Optimize this average separately for each ordering and for a stationary model centered at the mean predicted point. Count other orders tying or exceeding the chronological maximum.

* All seven additional nights favor chronological over reversed motion for each search size. On September 22, 2014, none of 719 other assignments match the score. On three two-frame nights there is just one alternative order.
* The July 2015 reports illustrate limitations. On July 20, several orderings tie at the score cap in the wider boxes. July 23 has only four common offsets in the largest box and none in the two smaller ones.
* This checks selection of **a peak within a chosen field**. The exposure choices, initial association and selection across seasons remain conditioned on the original search. The ranks cannot estimate the odds of a false link across the full survey.

### Remove the less decisive dates together

Run `python sensitivity.py` to reproduce the [joint omissions](data/sensitivity.json). Dropping both June pairs and August 8 leaves 28 positions with 0.161″ RMS. That fit predicts each omitted night to within 0.166″ RMS. Its September 15, 2027 forecast shifts 2.46″. Dropping July 23 as well leaves 25 positions, predicts each omitted night to within 0.198″ RMS and shifts the same forecast 4.12″. These are post-selection sensitivity tests. They leave the published fit, visit membership and filing unchanged.
