# Subaru 64 · A possible world twice as far out as Neptune

**Brandon Harvey · 15 December 2026 · Proposed linkage for independent review**

**One orbit fits 35 positions on ten Subaru nights across 1,009 days.** The fit places the object about 61 astronomical units from the Sun in July 2015. The strongest test would be a new season of observations. All ten nights come from one telescope.

On December 15, 2026 the Minor Planet Center acknowledged receipt of 25 additional positions under BH64HSC. The identity of the object and the proposed linkage remain open.

[Download positions](astrometry/primary.psv) · [Review the evidence](REVIEW.md) · [Find it in 2027](FOLLOWUP.md)

![Six Subaru exposures show a faint point crossing the field to the lower right over three hours](figures/trail.png)

*September 22, 2014. Read left to right across each row. Gold rings mark measured positions. Each panel shows the same sky, with north up and east left. White gaps mark missing data. Subaru Telescope / NAOJ and the HSC Collaboration.* [Remove the rings](figures/plain.png) · [Inspect all ten nights](figures/nights.png)

## Who found what?

COIAS contributors reported ten positions under **H493018, H493019 and H497339**. I propose that the three sequences belong to one object. I measured 25 additional positions on seven nights in the Subaru archive. OpenAI Codex assisted with searches, software, analysis and writing.

[10 reported positions](astrometry/original.psv) · [25 archival measurements](astrometry/additional.psv) · [Filing details](REPLAY.md#reports-and-submission)

## Which observations carry the result?

| Season | UTC nights | Positions | Evidence |
|---|---|---:|---|
| 2014 | September 22, October 1 | 11 | The September trail crosses two filters. Five October frames extend the arc. |
| 2015 | July 20, 22, 23 and August 8 | 13 | Three July reports started the search. Three August frames test the extension. |
| 2016 | August 1, September 5 | 7 | Five August exposures and a September pair separated by 72 minutes. |
| 2017 | June 24 and 27 | 4 | Two pairs near a turn in apparent motion. I used the June 24 offset to check June 27. |

I used the 2015–16 results to search 2014 and the longer arc to predict 2017. The fit excludes a lone September 18 spot, weaker July 2015 signals and alternate reductions of the same frames. No 2019 date qualified.

![Sky positions by season. The 2014 points lie east and south of the 2017 points.](figures/sky.png)

![In the three-pixel comparison the moving and fixed scores differ by only +0.069 and −0.029 on the last two dates.](guide/result.png)

[Figure data and code](REPLAY.md#rebuild-the-figure)

On June 27, 2017 a fixed source narrowly wins this [exposure-order test](CHALLENGE.md#how-much-does-local-peak-selection-matter). July 23, 2015 has no valid comparison at this radius. The scores compare the models on the same images and do not measure the probability that the link is real.

## Does the orbit predict a missing year?

The fit misses the measured positions by **0.152″ root mean square**, just under one HSC pixel. I removed each year in turn, refit the orbit and measured how far the predictions missed that year's positions.

| Omitted year | 2014 | 2015 | 2016 | 2017 |
|---|---:|---:|---:|---:|
| RMS error in the new refit | 0.234″ | 0.136″ | 0.306″ | 0.136″ |

The missing-year tests measure internal consistency. All the seasons were already known. [Check background sensitivity and orbit assumptions](REPLAY.md#measurement-limits).

## Verify offline

Run `python verify.py` after [installing the requirements](REPLAY.md#check-the-saved-evidence).

Expect 35 positions and 0.1519″ RMS for the saved orbit. [Rebuild the 25 additional positions](MEASUREMENTS.md) or [repeat the orbit fit](REPLAY.md#rebuild-the-measurements).

## Could a different camera extend the arc?

[DECam and OmegaCAM checks](OTHER-IMAGES.md) and [additional Chilean image tests](extension/README.md) yielded no secure extra night. The [follow-up guide](FOLLOWUP.md) gives predictions for another season.

## Credit and reuse

Please [cite Brandon Harvey](CITATION.cff) for the proposed linkage and additional measurements, COIAS contributors for the ten original positions, and the [HSC survey](https://doi.org/10.1093/pasj/psab122) for the observations. The National Astronomical Observatory of Japan operates Subaru Telescope on Maunakea. I acknowledge the cultural significance of Maunakea to the Native Hawaiian community.

© 2026 Brandon Harvey. [MIT](LICENSE) covers my code. [CC BY 4.0](LICENSE-CC-BY-4.0.txt) covers my original writing, graphics and tables. Third-party observations, images and catalogs retain their own terms.
