# Where to test the orbit

**September 2027 offers about 2″ of motion per hour.** An independent detection on a new date would test a decade of extrapolation. Start with several exposures spanning two or more hours. Repeat on another night if possible. Choose the search area and rejection rules before inspecting the images.

## Planning coordinates for Subaru

These are approximate airless directions from Maunakea at 10:00 UTC, in equatorial ICRS axes. Rates give the change to 11:00 UTC. Negative east means west. Check local visibility, Moon, depth and exact exposure times before requesting observations.

| Date in 2027 | RA (°) | Dec (°) | East (″/h) | North (″/h) | Largest shift (″) |
|---|---:|---:|---:|---:|---:|
| July 15 | 359.72215 | +4.93717 | −0.60 | −0.03 | 7.1 |
| August 15 | 359.50711 | +4.88415 | −1.46 | −0.46 | 6.8 |
| September 15 | 359.15659 | +4.75614 | −1.89 | −0.74 | 6.3 |
| October 15 | 358.79006 | +4.59989 | −1.73 | −0.78 | 5.8 |

[Recompute the forecasts](refit.py) with `python refit.py`. The last column gives the largest change when I omit one observing season and refit. That spread measures sensitivity to membership. Shared errors across all Subaru seasons could move the entire family. Allow a wider field and recalculate with current Earth rotation data and a second orbit code. The coordinates assume the linkage holds.

The [original reports](astrometry/original.obs) include i magnitudes 24.8–25.4 on July 20, 2015. Test depth with artificial moving sources through at least magnitude 26 in a comparable filter. The brightness today remains uncertain. Compare independent halves of the sequence and offset tracks. Report time, station, reference catalog, filter, per-frame uncertainty and rejected exposures along with detections.

## An immediate archival check

Start with the [six September 2014 exposures](data/exposures.csv) on a common sky grid. Measure centers without looking at the published offsets. Then check visits 85328 and 85368 in 2016 and both pairs in June 2017. The June dates lie near a turn in apparent motion. Inspect stationary light and alternate reductions before accepting a peak.
