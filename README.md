

# SIRIO

**S**tar-planet **I**nteraction and **R**adio-**I**nduced **O**bservations 

`SIRIO` (pronounced `See-ree-oh`) is a public Python code to predict the radio emission from
Sub-Alfvénic star-planet interaction (SPI), via the electron-cyclotron maser
instability mechanism. `Sirio` is the Spanish name of the brightest star in the night sky, `Sirius`.  


`SIRIO` computes the expected flux density from SPI (1) as a function of the orbital
distance (i.e., the semi-major axis) to the planet, or (2) as a function of the
exoplanetary magnetic field, or (3) as a function of the stellar wind mass loss rate.
For cases (2) and (3), the orbital distance of the planet to its host star is kept
fixed. 

The current version of the code assumes an isothermal Parker wind, so the user needs to
set up a temperatures for the corona/stellar wind. The code considers up to three
different geometries of the stellar wind magnetic field: a closed dipolar field, an open
Parker spiral, and a Potential Field Source Surface (PFSS), which is a hybrid model,
having a dipolar topology up to a certain radial separation from the host star, and
adopting an open Parker spiral beyond that radius. The effective radius of the planet,
i.e., the magnetosphere radius, is obtained as an equilibrium of pressures between the
wind and the planet.  The code can also take into account the free-free extinction of
the radio emission within the stellar wind, which is particularly relevant for
relatively low stellar wind temperatures, and/or high-values of the stellar wind
mass-loss rate, and/or low observing frequencies. 

The code can be run for a single target, or for a whole table of targets, provided by
the user. This is controlled from within file `setup.py` (`INPUT_TABLE = False` for a 
single target; `INPUT_TABLE = True` for a list of targets), which reads the
relevant input files in `INPUT/`. 

The current version automatically produces additional, useful plots of the
beta-mdot parameter space (beta is the efficiency in converting Poynting flux
into radio emission; mdot is the stellar mass-loss rate, in units of the solar
mass-loss rate). Those plots are much more informative than the ones we used
to use before.

## Release notes

### v1.1 (2026-12-19): bug fixes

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

##  Developers

* Miguel Pérez-Torres
* Luis Peña-Moñino
  
## Acknowledgments

If you use our code for your research, please recognize our work by citing the following paper: 

`Modelling magnetic star-planet interaction in the iconic M dwarfs Proxima Centauri, YZ Ceti and GJ 1151` by Luis Peña-Moñino and Miguel Pérez-Torres (accepted for publication in MNRAS, cite as arXiv:2508.20891,  	
https://doi.org/10.48550/arXiv.2508.20891). 


Please incude also the link to this
repository: https://github.com/mapereztorres/sirio. 
Note that the code to generate all figures published in the paper are located in the branch `sirio-paper`. 

If you copy parts of this code, or fully, please acknowledge this in your research and
repositories. We do not get any money for this, but our funding agencies recognize our
work, if it is of use to the community, so we rely on you.


## Running SIRIO

The main script is `sirio.py`. To be sure the code runs without any issues, run it within the `sirio` environment. To create the `sirio` environment, run the following commad:

``` 
conda env create -f sirio.yml 
```

To activate this environment, use 

``` 
$ conda activate sirio 
```

At this point, you simply run 

```
python sirio.py
```

## File structure

The following file structure of SIRIO should be self-explanatory. 

```
├── INPUT          - folder containing the input target/targets
│   ├── SINGLE-TARGETS - folder to host single targets of your choice
│   ├── table.csv  - A table containing multiple targets
│   └── target.py  - A file containing a single target 
├── LICENSE
├── OUTPUT         - folder containing the output. Creates a sub-folder per target
├── output.py      - module handling the output
├── pics           - folder containing figures 
│   ├── earth.jpg
│   ├── earth.png
├── plotting       - folder containing modules to handle the plots
│   ├── plot_diagnostic_plots.py
│   ├── plot_effective_radius.py
│   └── plot_flux_density.py
├── README.md
├── setup.py      - file to set up the parameters for the runs of sirio.py
├── sirio.py      - main script
├── sirio.yml     - yml file to create a python environment to run the code
└── SPIworkflow
    ├── constants.py  - file containing useful constants
    ├── freefree.py   - Module computing the free-free extinction
    ├── load_data.py  - Module to handle reading the data
    ├── spi.mplstyle  - Style file for the plots
    └── SPIutils.py   - Main module containing many useful functions
```

When you are done, it is good to deactivate the environment:

``` 
$ conda deactivate 
```

In case there are modifications of some dependencies, the file `sirio.yml` will eventually need to be modified, and you will need to update the environment, by running the followin commands.

```
conda activate sirio 
conda env update --name sirio --file sirio.yml --prune
```

If you encounter any issues, please submit an issue and/or let us know via e-mail: 
Miguel Pérez-Torres (torres@iaa.es) and Luis Peña-Moñino (lpm@iaa.es).

