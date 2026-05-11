# TauREx-Disk: Circumplanetary Disk Emission for TauREx 3

---

This plugin provides **circumplanetary disk and dusty emission models** for [TauREx 3](https://github.com/ucl-exoplanets/TauREx3_public), extending the direct imaging capabilities of TauREx. The plugin enables atmospheric retrievals including additional infrared emission components such as blackbody disk emission and optically thin small grain populations (silicates, etc.).

TauREx-Disk is designed for the atmospheric characterization of directly imaged exoplanets and planetary-mass companions exhibiting infrared excesses, silicate features or potential circumplanetary material. The plugin currently provides three disk emission models:

- `direct_disk_bb` : atmosphere + blackbody disk emission
- `direct_disk_silicates` : atmosphere + small grain emission
- `direct_disk_full` : atmosphere + blackbody + small grain emission

The small grain emission model uses precomputed `Qext` and `Qscat` grids to compute absorption efficiencies from  [TauREx-PCQ](https://zenodo.org/records/18784056):

$$Q_{\rm abs} = Q_{\rm ext} - Q_{\rm scat}$$


and integrates over a grain size distribution:


$$F_{\nu}^{\rm disk} =C\int_{a_{\min}}^{a_{\max}}\pi a^2a^{-3.5}Q_{\rm abs}(a,\nu)B_\nu(T_{\rm sil})\, da$$

The plugin was initially developed to investigate silicate emission and infrared excesses in young planetary-mass companions.

For any inquiries, please contact: mael.voyer@u-paris.fr

---

## 🔧 Features

- ✅ Compatible with TauREx direct imaging retrievals
- ✅ Supports additional circumplanetary disk emission components
- ✅ Blackbody disk emission model
- ✅ Physically motivated silicate grain emission model
- ✅ Combined blackbody + silicate emission model
- ✅ Fully retrievable disk temperatures and amplitudes
- ✅ Grain size distribution retrievals
- ✅ Uses precomputed Mie grids (`Qext`, `Qscat`)
- ✅ Compatible with arbitrary silicate opacity grids provided as `.h5` files

---

# 🔧 Available Models

| Model keyword | Description |
|---|---|
| `direct_disk_bb` | Atmosphere + blackbody disk emission |
| `direct_disk_silicates` | Atmosphere + optically thin small grain emission |
| `direct_disk_full` | Atmosphere + blackbody + optically thin small grain emission |

---

## 🔧 Required opacity grid format

The silicate models require `.h5` opacity grids containing:

- A `radius_grid` dataset with particle radii in microns (length `a`)
- A `wavenumber_grid` dataset with wavenumbers in cm$^{-1}$ (length `b`)
- A `Qext` dataset with extinction efficiencies of shape (`a`, `b`)
- A `Qscat` dataset with scattering efficiencies of shape (`a`, `b`)

The silicate absorption efficiencies are internally computed as:

```python
Qabs = Qext - Qscat
```

---

# 🔧 Disk Models

## 1. Blackbody disk model

The blackbody model adds a simple continuum component:

$$F_{\nu}^{\rm disk}=C_{\rm BB}B_\nu(T_{\rm BB})$$

This model is useful for:
- infrared excesses
- unresolved circumplanetary emission
- phenomenological disk modeling
- rapid exploratory retrievals

### Parameters

| Name | Description |
|---|---|
| `disk_T` | Disk blackbody temperature (K) |
| `disk_cste` | Multiplicative scaling constant |

---

## 2. Optically thin small grain emission model

The silicate model computes thermal emission from an optically thin grain population:

$$F_{\nu}^{\rm disk}=C_{\rm sil}\int\pi a^2a^{-3.5}Q_{\rm abs}(a,\nu)B_\nu(T_{\rm sil})\, da$$

using:
- precomputed Mie grids
- interpolation in grain size
- interpolation onto the TauREx spectral grid
- numerical integration over grain radius

### Parameters

| Name | Description |
|---|---|
| `disk_silicates_T` | Small grain temperature (K) |
| `disk_silicates_cste` | Multiplicative scaling constant |
| `disk_silicates_size_min` | Minimum grain radius (µm) |
| `disk_silicates_size_max` | Maximum grain radius (µm) |
| `number_silicates_parts` | Number of grain-size integration samples, default = 10 |
| `silicates_Qext_path` | Path to `Qext` grid |
| `silicates_Qscat_path` | Path to `Qscat` grid |

---

## 3. Full disk model

The full model combines:
- planetary atmosphere
- blackbody disk emission
- silicate grain emission


$$F_{\rm total}=F_{\rm atmosphere}+F_{\rm BB\,disk}+F_{\rm silicate\,disk}$$

This model enables hierarchical testing of:
- continuum infrared excesses
- silicate spectral features
- multi-component disk emission

---

# 💡 Usage Example in a TauREx parameter file (`parfile`)

## Blackbody disk model

```python
[Model]
model_type = direct_disk_bb
disk_T = 500
disk_cste = 10
```

---

## Silicate disk model

```python
[Model]
model_type = direct_disk_silicates

disk_silicates_T = 600
disk_silicates_cste = 1
disk_silicates_size_min = 0.01
disk_silicates_size_max = 10
number_silicates_parts = 15
silicates_Qext_path = path_to_Qext_grid.h5
silicates_Qscat_path = path_to_Qscat_grid.h5
```

---

## Full disk model

```python
[Model]
model_type = direct_disk_full

disk_T = 400
disk_cste = 5

disk_silicates_T = 700
disk_silicates_cste = 0.5

disk_silicates_size_min = 0.01
disk_silicates_size_max = 30

silicates_Qext_path = path_to_Qext_grid.h5
silicates_Qscat_path = path_to_Qscat_grid.h5
```

---

# ⚠️ Limitations

- The silicate model currently assumes:
  - optically thin emission
  - a single grain temperature
  - a single grain size distribution
  - no radial disk structure
  - no self-absorption

- The grain-size distribution is currently fixed to:

$$n(a)\propto a^{-3.5}$$

- The accuracy of the silicate model depends on the wavelength and radius coverage of the provided opacity grids.

- Grain radii outside of the provided `radius_grid` range will use the closest available grid point.

---

# 📚 Citation

If you use TauREx-Disk in your work, please cite:
- The TauREx-Disk publication (in preparation)
- The TauREx-PCQ paper [Voyer & Changeat (2026)](https://doi.org/10.1051/0004-6361/202558469) if you use the precomputed grids for the particles opacities
