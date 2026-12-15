# Subaru 64 · A possible world twice as far out as Neptune

**Brandon Harvey · 15 December 2026 · Proposed linkage for independent review**

Can three short trails from July 2015 explain a moving point in Subaru images from three other years? One orbit fits **35 positions on ten nights across 1,009 days**. It puts the object about 61 astronomical units from the Sun in July 2015. One astronomical unit is the average distance from Earth to the Sun.

**Could stationary light explain the returns?** [Tests across four seasons and other telescopes](CHALLENGE.md) show that a stationary source nearly ties the predicted motion on August 8 and June 24 and narrowly wins on June 27 in one test. [DECam and OmegaCAM image checks](OTHER-IMAGES.md) add no secure night.

**Try the measurement yourself.** [Rebuild the 25 positions from individual image patches](MEASUREMENTS.md) without using the final orbit as an answer key. The search used earlier estimates of the path. Three faint exposures proved particularly sensitive to background light. Omitting them shifted the September 2027 forecast by 0.16″. A new season remains the best test.

![Six Subaru exposures show a faint point crossing the field to the lower right over three hours](figures/trail.png)

*September 22, 2014. Read left to right across each row. Gold rings mark measured positions. Each panel shows the same sky, with north up and east left. White gaps mark missing data. Subaru Telescope / NAOJ and the HSC Collaboration.* [Remove the rings](figures/plain.png) · [Inspect all ten nights](figures/nights.png)

[Download positions](astrometry/primary.psv) · [Review the evidence](REVIEW.md) · [Find it in 2027](FOLLOWUP.md)

## Who found what?

COIAS contributors reported ten positions under **H493018, H493019 and H497339**. I propose that the three sequences belong to one object. I measured 25 additional positions on seven nights in the Subaru archive. OpenAI Codex assisted with searches, software, analysis and writing.

The [Minor Planet Center](identity/current.json) still listed the original reports as isolated on December 14. I found [no matching published orbit](REVIEW.md#check-prior-reports). On December 15, 2026 at 00:10 UTC, the MPC acknowledged receipt of my 25 additional measurements under BH64HSC (station T09). I requested review of the proposed linkage. Confirmation and discovery credit remain open. Another team may already know the object. Subaru 64 is a working label.

## Which observations carry the result?

| Season | UTC nights | Positions | Evidence |
|---|---|---:|---|
| 2014 | September 22, October 1 | 11 | The September trail crosses two filters. Five October frames extend the arc. |
| 2015 | July 20, 22, 23 and August 8 | 13 | Three July reports started the search. Three August frames test the extension. |
| 2016 | August 1, September 5 | 7 | Five August exposures and a September pair separated by 72 minutes. |
| 2017 | June 24 and 27 | 4 | Two pairs near a turn in apparent motion. I used the June 24 offset to check June 27. |

I used the 2015–16 results to search 2014 and the longer arc to predict 2017. The fit excludes a lone September 18 spot, weaker July 2015 signals and alternate reductions of the same frames. No 2019 date qualified. All ten nights come from one telescope.

![Sky positions by season. The 2014 points lie east and south of the 2017 points.](figures/sky.png)

## Does the orbit predict a missing year?

The fit misses the measured positions by **0.152″ root mean square**, just under one HSC pixel. I removed each year in turn, refit the orbit and measured how far the predictions missed that year's positions.

| Omitted year | 2014 | 2015 | 2016 | 2017 |
|---|---:|---:|---:|---:|
| RMS error in the new refit | 0.234″ | 0.136″ | 0.306″ | 0.136″ |

I already knew the positions when I chose the tests. They measure internal consistency. The original search tried many possible paths. [Timing and nearby-sky checks](REVIEW.md#could-unrelated-light-mimic-a-trail) probe specific alternatives. An independent observation in another season would give a stronger test.

The [nominal orbit](data/stability.json) takes about 570 years around the Sun, ranging from about 33 to 104 au. Its inclination is about 9°. The measurements span less than 1% of that orbit. They leave the object's size and physical nature open.

## Verify offline

With Python 3.13, run from the repository root. The first three steps prepare the environment. The tests use local files.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
python measure.py --check --controls > replay.csv
python refit.py
```

Allow about a minute after setup. Expect 35 positions, 0.1519″ RMS when checking the saved orbit, and 0.1517″ after the new fit. [Rebuild the figures and inspect the input data](REVIEW.md). If you find an earlier identification or a discrepancy, please open an issue with the visit or report IDs.

## Could a different camera extend the arc?

[Checks in Chile, 2013–2016](extension/README.md) add 28 new image measurements and a wider test of light in OmegaCAM images. No independent date survives. The WFI analysis includes a correction to an early forecast. The Subaru fit and filing are unchanged.

## Credit and reuse

Please [cite Brandon Harvey](CITATION.cff) for the proposed linkage and additional measurements, COIAS contributors for the ten original positions, and the [HSC survey](https://doi.org/10.1093/pasj/psab122) for the observations. The National Astronomical Observatory of Japan operates Subaru Telescope on Maunakea. I acknowledge the cultural significance of Maunakea to the Native Hawaiian community.

© 2026 Brandon Harvey. [MIT](LICENSE) covers my code. [CC BY 4.0](LICENSE-CC-BY-4.0.txt) covers my original writing, graphics and tables. Third-party observations, images and catalogs retain their own terms.
