# TauREx-Disk

TauREx-Disk extends the direct imaging model in [TauREx 3](https://github.com/ucl-exoplanets/TauREx3_public) to fit a planetary atmosphere together with infrared emission from circumplanetary material. It was initially developed to investigate silicate emission and dusty excesses in young planetary-mass companions such as HD 106906 b.

## Installation

From the repository directory, install the plugin in the Python environment where you run TauREx.

```bash
python -m pip install .
```

## Choosing a model

| TauREx model keyword | Components added to the planetary atmosphere |
| --- | --- |
| `direct_disk_bb` | One or more blackbody continua |
| `direct_disk_silicates` | One or more optically thin grain populations, each with its own absorption-efficiency grid |
| `direct_disk_full` | Both families, with independent numbers of blackbodies and grain populations |

The full model evaluates the planetary atmosphere once and adds the flux from each disk component at the system distance. Each blackbody has its own temperature and normalization. For each grain population, the model weights the Planck spectrum by the absorption cross section integrated over the grain-size distribution,

$$
F_{\lambda,j}^{\rm dust}
= \frac{C_j}{d^2} B_\lambda(T_j)
\int_{a_{\min,j}}^{a_{\max,j}}
\pi a^2 Q_{\rm abs,j}(a,\lambda)\,a^{-3.5}\,\mathrm{d}a .
$$

Here $d$ is the system distance and $C_j$ is the fitted normalization. All grains within a component have the same temperature. Separate components can represent different materials or the same material at different temperatures. The model assumes optically thin dust emission and omits radial structure and self-absorption.

## Parfile examples

These excerpts belong in a TauREx direct imaging parfile alongside the usual atmosphere, planet, and star sections. The numerical values illustrate the syntax. Replace the grid paths with your own.

### Two blackbody components

```ini
[Model]
model_type = direct_disk_bb
disk_T = 350, 800
disk_cste = 1e17, 2e16
```

Here the first normalization belongs to the 350 K component and the second to the 800 K component. For one blackbody, supply a single value for each parameter.

### One silicate population

```ini
[Model]
model_type = direct_disk_silicates
silicates_Qabs_path = grids/SiO_Qabs_grid.h5
disk_silicates_T = 600
disk_silicates_cste = 5e13
disk_silicates_size_min = 0.01
disk_silicates_size_max = 1.0
number_silicates_parts = 20
```

### One blackbody plus SiO and MgFeSiO₄

The order of the grid paths defines the dust component indices. In this example SiO is component 1 and MgFeSiO₄ is component 2. They have independent temperatures, normalizations, and upper grain-size limits, with one shared lower grain-size limit.

```ini
[Model]
model_type = direct_disk_full
disk_T = 800
disk_cste = 1e17

silicates_Qabs_path = grids/SiO_Qabs_grid.h5, grids/MgFeSiO4_Qabs_grid.h5
disk_silicates_T = 900, 400
disk_silicates_cste = 5e13, 1e15
disk_silicates_size_min = 0.01
disk_silicates_size_min_share = True
disk_silicates_size_max = 0.5, 2.0
number_silicates_parts = 20

[Fitting]
disk_T:fit = True
disk_silicates_T_1:fit = True
disk_silicates_T_2:fit = True
disk_silicates_size_min_share:fit = True
```

## Component lists and fitting names

For blackbodies, the longer of `disk_T` and `disk_cste` determines the component count. For silicates, each entry in `silicates_Qabs_path` defines one component. Numeric parameters accept either one value for all components in that family or a list with one value per component. Repeating a grid path lets two populations use the same material.

| Parameter | Meaning | Default |
| --- | --- | --- |
| `disk_T` | Blackbody temperature (K) | 500 |
| `disk_cste` | Blackbody normalization | 1 |
| `disk_silicates_T` | Grain temperature (K) | 500 |
| `disk_silicates_cste` | Grain emission normalization | 1 |
| `disk_silicates_size_min` | Lower grain radius (µm) | 0.001 |
| `disk_silicates_size_max` | Upper grain radius (µm) | 30 |
| `number_silicates_parts` | Log-spaced radius samples for integration, at least two per population | 10 |
| `silicates_Qabs_path` | HDF5 grid path for each grain population | Required for grain emission |

Each of the six physical parameters in the first six rows has its own boolean `_share` flag, which defaults to `False`. Grid paths and integration counts are fixed model inputs. A scalar gives all components the same starting value. Set the sharing flag explicitly to keep that value tied during retrieval. If you supply a list for a shared parameter, its initial values must agree.

| Configuration | Parameter name in `[Fitting]`, using grain temperature as the example |
| --- | --- |
| One grain population | `disk_silicates_T` |
| Two populations with independent temperatures | `disk_silicates_T_1`, `disk_silicates_T_2` |
| Multiple populations with `disk_silicates_T_share = True` in `[Model]` | `disk_silicates_T_share` |

Blackbody and silicate indices are counted separately from 1. A shared silicate temperature therefore leaves the blackbody temperatures independent.

## Absorption-efficiency grids

Supply one HDF5 file per material. Each file contains three datasets.

| Dataset | Shape | Contents |
| --- | --- | --- |
| `radius_grid` | `(n_radius,)` | Grain radii in µm |
| `wavenumber_grid` | `(n_wn,)` | Wavenumbers in cm⁻¹ |
| `Qabs` | `(n_radius, n_wn)` | Dimensionless absorption efficiencies, indexed by radius then wavenumber |

Both axes must contain at least two positive, finite, strictly monotonic values. Ascending and descending axes are supported when the rows and columns of `Qabs` follow the same ordering. Different materials may use different grids.

The model linearly interpolates efficiencies in radius, integrates over grain size, and interpolates the resulting spectrum onto the TauREx wavenumber grid. Outside the tabulated wavenumber range, that material contributes zero flux. Outside the tabulated radius range, the model linearly extrapolates from the nearest two rows. Choose grain-size priors within the grid coverage to keep the calculation in the interpolated regime.

**Migrating an existing parfile.** For legacy extinction and scattering grids on identical radius and wavenumber axes, compute `Qabs = Qext - Qscat` once and save it alongside those axes. Replace `silicates_Qext_path` and `silicates_Qscat_path` with `silicates_Qabs_path`. Single-component fitting names retain their unnumbered form.

## Future developments

Planned developments include radial disk structure, optically thick emission, scattered light, accretion luminosity, and self-consistent circumplanetary disk radiative transfer.

## Citation and contact

If you use TauREx-Disk in your work, please cite TauREx 3, TauREx-PCQ, and the corresponding TauREx-Disk publication (in preparation).

For inquiries, contact Maël Voyer at mael.voyer@u-paris.fr.
