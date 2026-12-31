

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

### v1.5 (2026-12-31): stellar fields

**Predicted flux densities change, for most targets by factors of 3-30: results
obtained with v1.2 should be recomputed.** The physics is that of v1.2.

* Two stellar fields. The large-scale field (`bfield_star`) is extrapolated to the
  orbit. The total surface field (`bfield_surface`, new and optional) sets the ECM
  frequency. A missing field is estimated.
* Coherent fields for every target of the reference table, from ZDI maps and Zeeman
  measurements.
* Bug fixes: the nominal value is included exactly in every grid, and the TXT values
  are those of the nominal point in every study.
* `docs/version-comparison.md` compares the nominal values with v1.2.

### v1.2 (2026-12-20): input options and figures

Same numerical results as v1.1.1. New options and clearer figures, several of
them contributed by Luis Peña-Moñino.

* Planetary magnetic field from the input table: with
  `B_planet_law = 'bfield_input'`, the value is read from a `B_pl(G)` column.
* Target selection: `D_STAR_RANGE`, `P_ORB_RANGE` and `B_STAR_RANGE` in
  `setup.py` (default: all targets). The targets left out are listed.
* Super-Alfvénic regions are shaded and labelled in the flux density figures.
* New figure with the power dissipated by each model (`S_poynting/`).
* Small figure fixes (see `CHANGELOG.md`).

### v1.1.1 (2026-12-20): speed

Same results as v1.1, faster. **Figures are now off by default: set
`PLOTS = True` in `setup.py` to save them.** Without figures a run is about
13 times faster than v1.1; all numerical outputs (screen, CSV, TXT) are kept.
With figures, a run is about 1.5 times faster than v1.1.

### v1.1 (2026-12-19): bug fixes

**Predicted flux densities change: results obtained with v1.0 should be recomputed.**

Besides the fixes below, v1.1 includes the developments merged into `main`
since v1.0 (sirio-paper, 2025-08-29) up to 2026-10-09.

* Planetary magnetic field (default `bfield_average` law): corrected Omega
  dependence of the Mizutani et al. (1992) law. Fields are stronger for longer
  orbital periods (x1.6 for Proxima b).
* Stretch-and-break model: uses the planet radius, as in Strugarek et al. (2022).
* Free-free absorption: standard radio Gaunt factor (optical depths ~9% smaller).
* The `B_PL` study runs again, and `B_planet_law = 'bfield_fixed'` uses the
  right units.
* Smaller fixes to diagnostic outputs (base coronal density, radial Alfven
  speed, T_corona format).
* New tools to compare results between two versions (`tools/`).

Known issue: nominal values are taken at the grid point closest to the nominal
parameters, so they can differ between studies by up to a factor of 2.

Full details, with the change factors for the reference targets, are in
[CHANGELOG.md](CHANGELOG.md).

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

