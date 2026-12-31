# Comparison between SIRIO versions

Nominal flux densities (mJy) and maximum ECM frequency (MHz) for the targets of
`tools/reference_targets.csv`, D_ORB study, at the nominal orbital distance. Each version
is run with its own reference table and default settings, in the three field
geometries. The other studies give the same nominal values from v1.5 on, when the
nominal value is included exactly in every grid. "–" means no value: there is no
magnetosphere above the planet surface, or the target was not in that table. The
Trappist-1 b row with 8 M_dot_sun (v1.2) became "Trappist-1 b Turnpenney" with
1 M_dot_sun in v1.5.

## v1.5 compared with v1.2

The changes come from the stellar fields of the reference table. With the v1.2 table,
v1.5 gives the v1.2 nominal values within 0-10 %, the effect of the exact nominal grid
point.

### PFSS

| Target | nu_max (MHz) | Alfvén wing (v1.2/v1.5) | Reconnection (v1.2/v1.5) | Stretch and break (v1.2/v1.5) |
|---|---|---|---|---|
| GJ1151 hypothetical 1 | 1.4e2/3.5e2 | 0.028 / 0.0078 | 0.12 / 0.02 | 0.24 / 0.084 |
| GJ1151 hypothetical 2 | 1.4e2/3.5e2 | 0.00055 / 0.00014 | 0.00073 / 0.00011 | 0.0082 / 0.0031 |
| GJ 896 Ab | 1.3e3/1e4 | 0.0023 / 0.028 | 0.0036 / 0.028 | 0.01 / 0.15 |
| HD 189733 b | 1.1e2/1.2e3 | 0.99 / 0.029 | 11 / 0.047 | 18 / 0.84 |
| Proxima b Reville | 1.7e3/1.7e3 | 0.00032 / 8.3e-05 | 0.004 / 0.00012 | 0.0044 / 0.0019 |
| Proxima b Turnpenney | 1.7e3/1.7e3 | 0.00076 / 0.00012 | 0.0035 / 6.2e-05 | 0.0044 / 0.0019 |
| Proxima b kavanagh | 5.6e2/1.7e3 | 0.00062 / 0.0001 | 0.002 / 0.00014 | 0.01 / 0.0026 |
| Trappist-1 b Reville | 1.7e3/1.7e3 | 0.00014 / 3.7e-05 | – / 0.00021 | – / 0.00029 |
| Trappist-1 b Turnpenney | 1.7e3/1.7e3 | 0.00091 / 6.6e-05 | – / 0.00016 | – / 0.00029 |
| YZCet b Model A | 6.2e2/6.2e3 | 0.0053 / 0.0011 | 0.021 / 0.0026 | 0.022 / 0.0053 |
| YZCet b Model B | 6.2e2/6.2e3 | 0.0045 / 0.00036 | 0.079 / 0.0039 | 0.067 / 0.0054 |

### Open Parker spiral

| Target | nu_max (MHz) | Alfvén wing (v1.2/v1.5) | Reconnection (v1.2/v1.5) | Stretch and break (v1.2/v1.5) |
|---|---|---|---|---|
| GJ1151 hypothetical 1 | 1.4e2/3.5e2 | 0.058 / 0.018 | – / 0.21 | – / 0.15 |
| GJ1151 hypothetical 2 | 1.4e2/3.5e2 | 0.0017 / 0.00052 | 0.01 / 0.0019 | 0.015 / 0.0055 |
| GJ 896 Ab | 1.3e3/1e4 | 0.0077 / 0.094 | – / 0.42 | – / 0.27 |
| HD 189733 b | 1.1e2/1.2e3 | 1.8 / 0.081 | – / 0.6 | – / 1.5 |
| Proxima b Reville | 1.7e3/1.7e3 | 0.00075 / 0.00024 | – / 0.0016 | – / 0.0035 |
| Proxima b Turnpenney | 1.7e3/1.7e3 | 0.0021 / 0.00049 | – / 0.0011 | – / 0.0035 |
| Proxima b kavanagh | 5.6e2/1.7e3 | 0.0013 / 0.00031 | 0.019 / 0.0019 | 0.018 / 0.0046 |
| Trappist-1 b Reville | 1.7e3/1.7e3 | 0.00064 / 8.8e-05 | – / – | – / – |
| Trappist-1 b Turnpenney | 1.7e3/1.7e3 | 0.0041 / 0.00021 | – / – | – / – |
| YZCet b Model A | 6.2e2/6.2e3 | 0.018 / 0.0033 | – / – | – / – |
| YZCet b Model B | 6.2e2/6.2e3 | 0.012 / 0.00074 | – / – | – / – |

### Closed dipole

| Target | nu_max (MHz) | Alfvén wing (v1.2/v1.5) | Reconnection (v1.2/v1.5) | Stretch and break (v1.2/v1.5) |
|---|---|---|---|---|
| GJ1151 hypothetical 1 | 1.4e2/3.5e2 | 0.2 / 0.035 | 0.35 / 0.036 | 2.4 / 0.62 |
| GJ1151 hypothetical 2 | 1.4e2/3.5e2 | 0.0058 / 0.0011 | 0.001 / 0.00011 | 0.3 / 0.08 |
| GJ 896 Ab | 1.3e3/1e4 | 3.8e-06 / 4.5e-05 | 9.1e-09 / 6.9e-08 | 0.00097 / 0.015 |
| HD 189733 b | 1.1e2/1.2e3 | 7.7 / 0.16 | 42 / 0.13 | 1.5e+02 / 7 |
| Proxima b Reville | 1.7e3/1.7e3 | 0.013 / 0.0015 | 0.011 / 0.00014 | 0.42 / 0.19 |
| Proxima b Turnpenney | 1.7e3/1.7e3 | 0.019 / 0.0021 | 0.0055 / 7e-05 | 0.42 / 0.19 |
| Proxima b kavanagh | 5.6e2/1.7e3 | 0.012 / 0.0018 | 0.0023 / 0.00016 | 0.96 / 0.24 |
| Trappist-1 b Reville | 1.7e3/1.7e3 | 0.0072 / 0.0018 | 0.062 / 0.0023 | 0.054 / 0.025 |
| Trappist-1 b Turnpenney | 1.7e3/1.7e3 | 0.03 / 0.0025 | – / 0.0014 | – / 0.025 |
| YZCet b Model A | 6.2e2/6.2e3 | 0.036 / 0.0067 | 0.03 / 0.0033 | 0.31 / 0.077 |
| YZCet b Model B | 6.2e2/6.2e3 | 0.056 / 0.0038 | 0.21 / 0.0084 | 0.96 / 0.077 |
