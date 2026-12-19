# Changelog

Release notes for SIRIO. The summary of each release is in `README.md`.

## v1.1 (2026-12-19): bug fixes

**Predicted flux densities change. Results obtained with v1.0 should be
recomputed.** The factors below are NEW/OLD ratios at the nominal position of
the planet, for the targets in `tools/reference_targets.csv` (Trappist-1 b,
YZ Ceti b, Proxima b, GJ 1151 hypothetical planets, and the giant planets
HD 189733 b and GJ 896 Ab).

Changes that modify the predicted fluxes:

* Beam solid angle (`setup.py`): `OMEGA_MIN` and `OMEGA_MAX` were swapped and
  ten times too large (1.6 and 0.5 sr). They are now 0.16 sr (the Io-Jupiter
  value) and 0.48 sr. The maximum flux grows by a factor of 10, the minimum by
  1.04, and the intermediate (geometric-mean) flux by about 3.2. The min-max
  band now has the right order.
* Mizutani et al. (1992) moderate-rotation law (`bfield_average`): the
  magnetic moment scales as Omega^(3/4), not Omega^(3/2). Tidally locked
  planets get stronger fields, the more so the longer the orbital period:
  B_planet is 1.6 times larger for Proxima b (11 d) and 2.9 times larger for
  GJ 896 Ab (284 d). Together with the solid angle, the Alfven-wing and
  reconnection fluxes grow by factors of 3.2 to 4.4 (up to 7.1 for the
  Alfven wing of GJ 896 Ab, which is super-Alfvenic at its orbit).
* Stretch-and-break power: uses the planet radius, as in Strugarek et al.
  (2022, Eqs. 5-6), not the magnetopause radius. Together with the changes
  above, the stretch-and-break flux changes by factors of 1.2 to 5.6.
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
parameters. In the `M_DOT` study the grid starts at `M_DOT_MIN`, and in the
`B_PL` study the grid is linear with a step of about 0.05 G, so the nominal
flux can differ between studies by up to a factor of 2 for weak planetary
fields or mass-loss rates below `M_DOT_MIN`.
