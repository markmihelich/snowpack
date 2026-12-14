# Checks for the Ride fork's fixes (2026-12-14)

Test case: the bundled example `doc/examples/cfgfiles/io_all_normal_vapour_transport.ini` (station SDK, with soil),
2007-10-15 to 2008-06-01, with `ENABLE_VAPOUR_TRANSPORT = FALSE`. Bucket runs as given; Richards runs with
`WATERTRANSPORTMODEL_SNOW` and `WATERTRANSPORTMODEL_SOIL = RICHARDSEQUATION`. Built with
`-O3 -flto -march=x86-64-v2` on Linux (GCC), one core. Outputs compared line by line (`.pro`, `.met`, `.haz`,
`.sno`; the `.ini` echo differs only by the new keys' lines).

## Keys off: upstream's output

| Run | Upstream a9a251e | Fork, keys off |
|---|---|---|
| Bucket | | `.pro` 66,324 lines, `.met` 1,856, `.haz`, `.sno`: identical |
| Richards (snow and soil) | | `.pro`, `.met`, `.haz`, `.sno`: identical |

## `FAST_FREEZE_BISECTION = TRUE`

| Richards run | CPU (user) | Output |
|---|---|---|
| upstream | 220 s | |
| fork, key off | 208 s | identical to upstream |
| fork, key on | **73 s** | identical to key off (`.pro`, `.met`, `.haz`, `.sno`) |

About 65 % less CPU for this case; no "failed to converge" warnings in either run.

## `WETTING_COUNTS_REFROZEN = TRUE`

Bucket run, against key off:
- First change: 2007-11-27, rain at -4 to -5 C air onto a 12 cm cold pack. The rained-on element (25th from the
  bottom) stays decomposing fragments (220, then 230) with the key off; with it on it is typed melt forms (722) through
  at least the next 15 h of profiles.
- Over the season: melt-form element-profiles 42,366 -> 43,306 (+2.2 %), MFcr 31,539 -> 31,947, profiles holding a
  melt-freeze crust 1,221 -> 1,229.
- Bulk effect is small: snow depth differs by at most 0.45 cm (mean +0.07), SWE by at most 1.2 mm (mean -0.1),
  albedo by at most 0.01; same melt-out date (2008-05-18).
- CPU 17.6 s -> 18.0 s.
