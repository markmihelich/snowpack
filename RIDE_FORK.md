# SNOWPACK, Ride fork

This is SNOWPACK from WSL/SLF's GitLab (https://gitlabext.wsl.ch/snow-models/snowpack), upstream commit `a9a251e`
(2026-12-08), with a few fixes. The fork is used by the snow column model of Ride (ShredCast), a trail and snow
conditions app for the Pacific Northwest. Each fix sits behind a key in `[SnowpackAdvanced]`. Every key defaults to
off, and with every key off the model runs upstream's code path and gives upstream's output.

The branch `upstream` tracks WSL's GitLab; `main` is upstream plus the fixes below. License: unchanged from upstream
(see `License.txt` and the GPL v3-or-later notices in the source files).

## Fixes

### `WETTING_COUNTS_REFROZEN` (default `false`): rain and melt that refreeze within one step are marked wet

`snowpack/snowpackCore/Metamorphism.cc`, the first-wetting test in `metamorphismDEFAULT`.

The first-wetting test (`theta[WATER] > 0.015`, marker below 10) runs in metamorphism, after water transport and the
subsurface phase change of the same calculation step (`Snowpack.cc`, `runSnowpackModel`). With the bucket scheme
the phase change freezes all liquid water in a cold element (`PhaseChange::theta_r = 0`). Rain on cold snow, or
meltwater that percolates into a cold layer and freezes within the step, therefore leaves `theta[WATER] = 0` when
the test runs. The element gains ice but is never marked wet, so it never becomes a melt form or a melt-freeze
crust; it is typed `IFil` only once its dry density passes 700 kg/m3. Freezing rain and rain on cold snow are common
in maritime climates, so these crusts were missing from the profile.

With the key `true`, the test also counts the water that froze in the element during the step: the step's net
freezing, `-dth_w` where `dth_w < 0` (`dth_w` is reset by `PhaseChange::initialize` at the step's first sub-step and
accumulated by every phase change in the step). The element is then marked wet (mk + 10) and, once colder than the
melting point by 0.3 K, a melt-freeze crust (mk + 20), as for water that stayed liquid over a step boundary.

### `FAST_FREEZE_BISECTION` (default `false`): the soil-freezing bisection without repeated calls

`snowpack/snowpackCore/ReSolver1d.cc`, the soil-freezing bisection in `SolveRichardsEquation`.

Each bisection iteration evaluated the van Genuchten retention curve 12 times:
- 4 of them the same loop-invariant `fromHtoTHETA(hw0)`;
- 3 for a secant estimate that is then thrown away ("For now, only consider bisect. Secant calculation needs
  verification");
- 2 for end-point values that only the secant uses;
- the two end points' errors again, although one end point is the previous iteration's midpoint.

In a run with Richards water transport in freezing soil this loop took about 71 % of the CPU time. With the key
`true`, the loop computes `fromHtoTHETA(hw0)` once per element, the midpoint's error once, and keeps an end point's
error when it moves to the midpoint. Every value the algorithm uses is computed by the same expression as before, so
the result is the same; only the calls are fewer.

## Checks

See `RIDE_FORK_CHECKS.md` for the runs behind each fix: upstream's output reproduced with the keys off, the
bisection's output unchanged and its time with the key on, and what the wetting fix changes in a season.
