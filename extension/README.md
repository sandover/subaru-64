# Can another camera follow the Subaru orbit?

**No secure recovery.** I measured 29 additional exposures with DECam and WFI. I also tested three previously measured DECam frames and 15 OmegaCAM images with a wider set of comparisons. All 35 positions in the orbit still come from Subaru.

The key question for each telescope is whether light moves with the prediction. A faint patch can also be stationary, can move the wrong way, or can disappear when half the pictures are removed. In the table, each count compares the predicted score with nearby paths shifted by the same amount throughout a sequence. Smaller counts favor the prediction. Nearby paths share pixels and the choice of tests followed earlier searches. None of the ranks is a discovery probability.

| Camera and UTC dates | Comparison | Paths scoring at least as high |
|---|---|---:|
| DECam, August 5–6, 2013 | Six frames across two nights | 75/432 |
| WFI, July 26, 2014 | Two frames 35 minutes apart, revised forecast | 54/280 |
| WFI, July 26 and August 1, 2014 | All three frames, revised forecast | 48/280 |
| OmegaCAM, November 6–7, 2015 | Difference between the two locations, wider field | 66/4,888 |
| DECam, August 17, 2016 | 21 frames from the same night | 160/432 |
| DECam, September 26, 2016 | Two frames from the same night | 9/432 |

## The strongest apparent return

The [OmegaCAM reanalysis](wide.txt) compares flux at the predicted point with flux at the mean forecast for the other night, about 30″ away. At each position I subtract the median and scale by 1.4826 times the median absolute deviation of nearby samples. I clip these scores at ±5 before subtraction. Average the ten g and i frames on November 6 and the five r frames on November 7 separately, then give the two nights equal weight.

Only 2 of 432 nearby translations do as well on the [initial grid](paired.json), spaced every 2.5″ out to ±25″ on each axis and excluding radii below 5″. I then [expanded the grid](wide.npz) to ±90″ and tested the outer positions separately. Splitting the images by alternating exposures within each filter gives very different ranks of 30/4,888 and 1,135/4,888. The i-band contrast is negative. When testing motion within each band, 495/4,888 outer paths show at least as much improvement over stationary light. Differences in color, seeing and source crowding can affect the two dates differently.

The wide simulation adds a Gaussian source through the same smoothing and interpolation for each pixel phase. It assumes equal magnitudes across filters, negligible light at the opposite location and no added shot noise. The [small-grid experiment](compare.py) adds ideal flux directly. Neither estimates calibrated completeness.

## Could the orbit extend back to 2013?

* [DECam in 2013](early.txt). The forecast moves about 40″ in a day. The mean score of 0.465 beats holding the source at either night's mean (0.358 and 0.300) and swapping the two dates by filter (0.165). Neither night wins decisively on its own.
* [WFI in 2014](alternate.txt). A tentative excess of 1.39 local scatter units in the first July image falls to −0.16 in the next. The August image alone cannot establish motion. These 1,867-second images use a medium-band filter centered near 516 nm. The broad g magnitudes of reference stars provide only a rough scale.
* [DECam in 2016](august.txt). The predicted travel is 0.90″. Moving, stationary and reversed scores are 0.051, 0.054 and 0.074. The alternating halves have opposite signs. Exposure 565682 stands out at 3.24, but in the [post-selection i-band check](i-test.txt) a stationary source narrowly wins.

The [September 2016 pair](september.txt) combines previously examined i exposure 577360 and newly retrieved r exposure 577361. The predicted movement is just 0.071″. Scores are 1.260 moving, 1.217 stationary and 1.174 in reverse. The small separation and two different filters prevent a useful motion test. The g exposure 577362 timed out. A separate header request for 571402 also timed out. Including this pair and the August 2016 sequence, 44 of the 67 entries in [the original DECam table](../other/decam.json) have detector checks. The 2013 observations are separate.

For DECam I used the [same image filter](../flux.py) and the smaller sky grid above, clipping at ±5 and taking an unweighted mean. I looked for agreement between halves, a win over motion controls and a score above every translation. In [source simulations](sensitivity.txt) only one of 432 placements at magnitude 25 beats that threshold in each sequence. These add an ideal response at the measured stellar width and detector pixel phase to the clipped samples, then clip again. They omit trailing and extra shot noise. The nominal source may have very different colors. Neither result establishes an upper limit.

### WFI calibration and forecast correction

I matched stellar triangles, required at least 20 distinct matches and checked plate scale before measuring light. [Quadratic fits](solution.json) used 80, 93 and 103 matches with median in-fit residuals of 0.027″, 0.027″ and 0.031″. The [nearby-star check](stars-test.txt) includes possible calibration stars. The measurement fits a Gaussian blurred along each predicted trail plus constant background in a 25-pixel square. The grid extends ±20″ at 2.5″ intervals. No dedicated flat-field or cosmic-ray correction was applied.

The [original WFI predictions](wfi.json) used a Sun-centered integration. All three exposures precede the orbit epoch. The interpolation grid for planetary positions stopped before that epoch, forcing extrapolation during the initial backward integration. Extending the grid through the epoch brings the forecasts within 0.006″ of a separate integration about the Solar System barycenter. The original predictions differ from the latter by up to 0.059″. I used the [barycentric forecasts](alternate.json) for the revised test. The [original ranks](wfi-test.txt) of 53/280 and 44/280 become 54/280 and 48/280. The conclusion is unchanged. The 27 DECam predictions agree within 0.009″ between the two methods. The Subaru orbit does not use the WFI data.

## Reproduce the checks

From this folder with the repository's [Python packages](../requirements.txt), run

```sh
python forecasts.py
python replay.py
python compare.py
python testwide.py
```

These check predictions, rescore [2013](early.npz), [2016](august.npz) and both WFI reductions ([original](wfi-samples.npz), [revised](alternate.npz)), then compare the two OmegaCAM grids. They use saved measurements. The calculations below remeasure archive pixels. Use a separate fresh scratch checkout for each camera because some commands regenerate the data files.

1. **Blanco DECam.** Retrieve each calibrated detector with the [NOIRLab API](https://astroarchive.noirlab.edu/api/docs/) at `https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus={index}`. For the [six 2013 exposures](approximate.json) use extension 33, detector N2. For [565672 through 565692](../other/decam.json) use extension 17, S19. Save each as EXPOSURE-CHIP.fits.fz in this folder. Compare the hashes in early.txt and august.txt. The 2016 check reuses 565683 and 565686. For the September pair use extension 37, detector N7. Run `python autumn.py` to rebuild [the pair](september.npz). Run `python early.py`, `python stack.py`, `python inspect_i.py` and `python sensitivity.py`. No separate mask or weight image enters the filters.
2. **La Silla WFI.** Run `python wfi_fetch.py` for the three public [ESO](https://archive.eso.org/) images with curl and uncompress available. Verify unpacked FITS and the supplied [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/) reference stars with `shasum -a 256 -c wfi.sha256`. The mean catalog search used center (352.4967°, 0.6867°), radius 0.45°, at least five detections and rMeanPSFMag below 20.5. Run `python solve.py`, `python check_stars.py`, `python measure.py` and `python measure.py --alternate`.
3. **VST OmegaCAM.** Use the [15 g, i and r CCD 92 files](../OTHER-IMAGES.md) from ESO program 096.B-0501(B), with the original primary FITS header followed by the exact compressed CCD extension, named DATASET_ID-ccd92.fits.fz. Run `python crossover.py` and `python wide.py`, then repeat the last two offline commands. The extraction scripts check the saved CCD hashes before calibration.
