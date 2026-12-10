from pathlib import Path

import h5py
import numpy as np
from taurex.constants import PI
from taurex.model import DirectImageModel
from taurex.util.emission import black_body


def _load_grid(path):
    with h5py.File(path, "r") as source:
        radii = source["radius_grid"][:]
        wn = source["wavenumber_grid"][:]
        qabs = source["Qabs"][:]
    if radii.ndim != 1 or wn.ndim != 1 or min(radii.size, wn.size) < 2:
        raise ValueError(f"{path}: expected two 1-D axes with at least two points")
    if qabs.shape != (radii.size, wn.size):
        raise ValueError(f"{path}: Qabs must have shape (radius, wavenumber)")
    if radii[0] > radii[-1]:
        radii, qabs = radii[::-1], qabs[::-1]
    if wn[0] > wn[-1]:
        wn, qabs = wn[::-1], qabs[:, ::-1]
    for axis in (radii, wn):
        if not (np.all(np.isfinite(axis)) and axis[0] > 0 and np.all(np.diff(axis) > 0)):
            raise ValueError(f"{path}: grid axes must be positive, finite and monotonic")
    return radii, wn, qabs


def _component_values(name, value, count):
    values = np.atleast_1d(np.asarray(value, dtype=float))
    if values.ndim != 1 or values.size not in (1, count):
        raise ValueError(f"{name} requires one value or one per Qabs path ({count})")
    return np.broadcast_to(values, (count,)).copy()


class DirectImage_Disk_Silicates_Model(DirectImageModel):
    """Add optically thin grain emission to the direct-imaging spectrum.

    Each silicates_Qabs_path entry defines one component. Supply temperatures
    in kelvin and radius limits in microns. Scalars initialize all components.
    A *_share flag ties that fitting parameter across the component list.
    number_silicates_parts sets the fixed number of log-spaced quadrature
    points per component. Each Qabs array is indexed by radius, then wavenumber.
    """

    def __init__(self, planet=None, star=None, pressure_profile=None,
                 temperature_profile=None, chemistry=None, nlayers=100,
                 atm_min_pressure=1e-4, atm_max_pressure=1e6, ngauss=4,
                 disk_silicates_T=500, disk_silicates_cste=1,
                 disk_silicates_size_max=30, disk_silicates_size_min=0.001,
                 number_silicates_parts=10, silicates_Qabs_path=None,
                 disk_silicates_T_share=False, disk_silicates_cste_share=False,
                 disk_silicates_size_max_share=False, disk_silicates_size_min_share=False):
        super().__init__(planet, star, pressure_profile, temperature_profile, chemistry,
                         nlayers, atm_min_pressure, atm_max_pressure, ngauss=ngauss)
        if silicates_Qabs_path is None:
            raise ValueError("Supply silicates_Qabs_path for the silicate model")
        paths = ([silicates_Qabs_path] if isinstance(silicates_Qabs_path, (str, Path))
                 else list(silicates_Qabs_path))
        paths = [Path(path).expanduser().resolve() for path in paths]
        grids = {path: _load_grid(path) for path in dict.fromkeys(paths)}
        self._grids = [grids[path] for path in paths]
        counts = _component_values("number_silicates_parts", number_silicates_parts, len(paths))
        if not np.all(np.isfinite(counts) & (counts >= 2) & (counts == np.floor(counts))):
            raise ValueError("number_silicates_parts must contain integers of at least two")
        self._number_silicates_parts = counts.astype(int)
        for name, initial, shared, bounds in (
            ("disk_silicates_T", disk_silicates_T, disk_silicates_T_share, [50, 1000]),
            ("disk_silicates_cste", disk_silicates_cste, disk_silicates_cste_share, [0.01, 100]),
            ("disk_silicates_size_min", disk_silicates_size_min, disk_silicates_size_min_share, [0.001, 10]),
            ("disk_silicates_size_max", disk_silicates_size_max, disk_silicates_size_max_share, [0.1, 100]),
        ):
            values = _component_values(name, initial, len(paths))
            setattr(self, "_" + name, values)
            if paths:
                self._register_component_parameters(name, values, shared, bounds)

    def _register_component_parameters(self, name, values, shared, bounds):
        if shared and not np.all(values == values[0]):
            raise ValueError(f"{name}_share requires equal initial {name} values")
        for index in range(1 if shared else len(values)):
            suffix = "" if len(values) == 1 else ("_share" if shared else f"_{index + 1}")
            fit_name = name + suffix

            def read(model, index=index):
                return values[index]

            def write(model, value, index=index):
                if shared:
                    values[:] = value
                else:
                    values[index] = value

            self.add_fittable_param(fit_name, fit_name, read, write, "linear", True, bounds)

    def compute_silicates_disk_emission(self, wngrid, T_sil, disk_silicates_size_max,
                                        disk_silicates_size_min, disk_silicates_cste,
                                        component=0):
        """Integrate pi*a^2 Qabs B(T)/pi over the a^-3.5 grain distribution."""
        radii, wn, qabs = self._grids[component]
        sizes = np.geomspace(disk_silicates_size_min, disk_silicates_size_max,
                             self._number_silicates_parts[component])
        # Use the same linear radius interpolation (and edge extrapolation) as v1.
        lower = np.clip(np.searchsorted(radii, sizes) - 1, 0, len(radii) - 2)
        fraction = (sizes - radii[lower]) / (radii[lower + 1] - radii[lower])
        efficiencies = qabs[lower] + fraction[:, None] * (qabs[lower + 1] - qabs[lower])
        sizes_m = sizes * 1e-6
        # Integrate before spectral interpolation. Both operations are linear.
        integrand = PI * sizes_m[:, None] ** -1.5 * efficiencies
        integrated = np.sum((integrand[:-1] + integrand[1:]) *
                            (0.5 * np.diff(sizes_m))[:, None], axis=0)
        opacity = np.interp(wngrid, wn, integrated, left=0.0, right=0.0)
        return disk_silicates_cste * opacity * (black_body(wngrid, T_sil) / PI)

    def path_integral(self, wngrid, return_contrib):
        intensity, mu, weights, tau = self.evaluate_emission(wngrid, return_contrib)
        flux = self.compute_final_flux(2 * PI * sum(intensity * (weights / mu))).ravel()
        disk_flux = sum(self.compute_silicates_disk_emission(
            wngrid, self._disk_silicates_T[i], self._disk_silicates_size_max[i],
            self._disk_silicates_size_min[i], self._disk_silicates_cste[i], i)
            for i in range(len(self._grids)))
        return flux + disk_flux / (self._star.distance * 3.08567758e16) ** 2, tau

    @classmethod
    def input_keywords(cls):
        return ["direct_disk_silicates", "directimage_disk_silicates"]
