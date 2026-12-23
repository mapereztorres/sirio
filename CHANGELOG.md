# Changelog

Release notes for SIRIO. The summary of each release is in `README.md`.

## v1.2 (2026-12-20): input options and figures

No change in any numerical result: screen output, CSV and TXT files are identical
to v1.1.1 (all three studies, the 11 targets in `tools/reference_targets.csv`).
Brings into `main` the useful parts of the `develop` branch (Luis Peña-Moñino,
October 2026), reviewed and adapted.

- `B_planet_law = 'bfield_input'` reads the planetary field, in Gauss, from a
  `B_pl(G)` column of the input table (with `INPUT_TABLE = True`), or from `B_pl`
  in `target.py`. A missing column or an empty or invalid value stops the run with
  an error that names the target.
- Target selection: `D_STAR_RANGE` (pc), `P_ORB_RANGE` (days) and `B_STAR_RANGE`
  (G) in `setup.py`, as `(min, max)`. `None` means no limit and limits are
  inclusive; the default selects every target. With a limit set, a target with an
  empty value in that column is left out. A summary of the targets kept and left
  out, with the reason, is printed. `get_spi_data` now reads a single table format
  (the other input files no longer exist).
- Flux density figures: super-Alfvénic regions (M_A > 1) are shaded in purple,
  with a line at each sub/super-Alfvénic boundary and a "SUPER-ALFVÉNIC" label.
  They replace the black hatched band.
- New figure, saved with `PLOTS = True` in `OUTPUT/<target>/S_poynting/`: the power
  dissipated by the Alfvén wing, reconnection and stretch-and-break models, in W.
  The y-axis adapts to the curves.
- With `PLOT_M_A = True`, the M_A panel uses the x range of the flux panel, so
  both panels are aligned.
- Settings special-cased by target name for the paper figures (YZ Cet b,
  Proxima b kavanagh) are removed; tag `v1.0` reproduces those figures.

## v1.1.1 (2026-12-20): speed

No change in any result: screen output, CSV and TXT files are identical to v1.1
(all three studies, the 11 targets in `tools/reference_targets.csv`).

- `v_stellar_wind` evaluates the Lambert W function on the whole distance array at
  once instead of point by point. On its own, this makes the numerical part of a
  run (M_DOT study, without plots) about 4 times faster than in v1.1.
- `freefree.wind_profile` computes the wind speed along the line of sight once per
  target; `ff_absorption` reuses it for every mass-loss rate and field geometry
  (the wind speed does not depend on M_dot). On its own, this makes the numerical
  part about 7.5 times faster. Together with the previous change, about 8 times
  faster: once the profile is reused, the wind solver is called only a few times
  per target.
- New `PLOTS` switch in `setup.py`, **default `False`: figures are no longer saved
  unless `PLOTS = True`**. With `PLOTS = False` no figure is laid out, drawn or
  saved; all numerical outputs are kept.
- Overall (all three studies, 11 targets): with plots, a run takes about 70% of
  the v1.1 time (1.5 times faster), since most of the time now goes into the
  figures. Without plots, it takes about 12% of the time with plots (8.5 times
  faster), i.e. about 8% of the v1.1 time (13 times faster).

## v1.1 (2026-12-19): bug fixes

**Predicted flux densities change. Results obtained with v1.0 should be
recomputed.** Besides the fixes below, v1.1 includes the developments merged
into `main` since v1.0 (sirio-paper, 2025-08-29) up to 2026-10-09.

The factors below are ratios between v1.1 and `main` before this release, at
the nominal position of the planet, for the targets in
`tools/reference_targets.csv` (Trappist-1 b, YZ Ceti b, Proxima b, GJ 1151
hypothetical planets, and the giant planets HD 189733 b and GJ 896 Ab).

Changes that modify the predicted fluxes:

* Mizutani et al. (1992) moderate-rotation law (`bfield_average`): the
  magnetic moment scales as Omega^(3/4), not Omega^(3/2). Tidally locked
  planets get stronger fields, the more so the longer the orbital period:
  B_planet is 1.6 times larger for Proxima b (11 d) and 2.9 times larger for
  GJ 896 Ab (284 d). The Alfven-wing and reconnection fluxes grow by factors
  of 1.0 to 1.4 (up to 2.2 for the Alfven wing of GJ 896 Ab, which is
  super-Alfvenic at its orbit).
* Stretch-and-break power: uses the planet radius, as in Strugarek et al.
  (2022, Eqs. 5-6), not the magnetopause radius. Together with the stronger
  planetary fields, the stretch-and-break flux changes by factors of 0.4 to
  1.7.
* Free-free absorption: standard radio Gaunt factor,
  g = 9.77 + 1.27 log10(T^1.5 / (Z nu)). Optical depths are about 9% smaller;
  this matters only where the absorption is strong.
* Reconnection (and stretch-and-break) are masked wherever the magnetopause
  is at or below the planet surface (`R_obs <= R_p`); results are unchanged.

Changes that do not modify the predicted fluxes:

* Radial Alfven speed: missing factor 4 pi in Gaussian units (diagnostic only).
* Density at the base of the corona (output): computed with the wind speed at
  R_star, not at the orbit: 8 to 56 times larger for the reference targets in
  the `M_DOT` and `B_PL` studies, about 5% larger in `D_ORB` (which used
  1.02 R_star).
* `T_corona` is written with three decimals (1.5e6 K was written as 2e+06).
* Default planetary field (`B_planet_law = 'bfield_fixed'`): correct units; an
  unknown `B_planet_law` now raises an error.
* The `B_PL` study runs again (it failed with an `IndexError` since August
  2025).
* New tools to compare two revisions before a release:
  `tools/reference_run.sh` and `tools/compare_outputs.py`.

Known issue: the nominal values reported for each target (e.g. in the
comparison of all targets) are taken at the grid point closest to the nominal
parameters.  In the `M_DOT` study the grid starts at `M_DOT_MIN`, and in the
`B_PL` study the grid is linear with a step of about 0.05 G, so the nominal
flux can differ between studies by up to a factor of 2 for weak planetary
fields or mass-loss rates below `M_DOT_MIN`.
