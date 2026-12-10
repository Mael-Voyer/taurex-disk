import numpy as np
from taurex.constants import PI
from taurex.util.emission import black_body

from .directimage_disk_silicates import DirectImage_Disk_Silicates_Model


class DirectImage_Disk_Full_Model(DirectImage_Disk_Silicates_Model):
    """Direct imaging with independent blackbody and silicate component lists.

    Each Qabs path defines one silicate component. The longer of disk_T and
    disk_cste sets the blackbody count. Scalars initialize all blackbodies.
    A *_share flag ties its parameter within the corresponding component family.
    Omit silicates_Qabs_path for zero silicates, or pass two empty blackbody
    lists for zero blackbodies.
    """

    def __init__(self, planet=None, star=None, pressure_profile=None,
                 temperature_profile=None, chemistry=None, nlayers=100,
                 atm_min_pressure=1e-4, atm_max_pressure=1e6, ngauss=4,
                 disk_silicates_T=500, disk_silicates_cste=1,
                 disk_silicates_size_max=30, disk_silicates_size_min=0.001,
                 number_silicates_parts=10, silicates_Qabs_path=None,
                 disk_T=500, disk_cste=1,
                 disk_T_share=False, disk_cste_share=False,
                 disk_silicates_T_share=False, disk_silicates_cste_share=False,
                 disk_silicates_size_max_share=False, disk_silicates_size_min_share=False):
        super().__init__(
            planet=planet, star=star, pressure_profile=pressure_profile,
            temperature_profile=temperature_profile, chemistry=chemistry, nlayers=nlayers,
            atm_min_pressure=atm_min_pressure, atm_max_pressure=atm_max_pressure, ngauss=ngauss,
            silicates_Qabs_path=[] if silicates_Qabs_path is None else silicates_Qabs_path,
            disk_silicates_T=disk_silicates_T, disk_silicates_cste=disk_silicates_cste,
            disk_silicates_size_max=disk_silicates_size_max,
            disk_silicates_size_min=disk_silicates_size_min,
            number_silicates_parts=number_silicates_parts,
            disk_silicates_T_share=disk_silicates_T_share,
            disk_silicates_cste_share=disk_silicates_cste_share,
            disk_silicates_size_max_share=disk_silicates_size_max_share,
            disk_silicates_size_min_share=disk_silicates_size_min_share,
        )
        temperatures = np.atleast_1d(np.asarray(disk_T, dtype=float))
        scales = np.atleast_1d(np.asarray(disk_cste, dtype=float))
        if temperatures.ndim != 1 or scales.ndim != 1:
            raise ValueError("disk_T and disk_cste must be scalars or 1-D lists")
        count = max(temperatures.size, scales.size)
        if any(values.size not in (1, count) for values in (temperatures, scales)):
            raise ValueError("disk_T and disk_cste must have matching lengths or one value")
        self._disk_T = np.broadcast_to(temperatures, (count,)).copy()
        self._disk_cste = np.broadcast_to(scales, (count,)).copy()
        if count:
            self._register_component_parameters("disk_T", self._disk_T, disk_T_share, [50, 1000])
            self._register_component_parameters("disk_cste", self._disk_cste, disk_cste_share, [0.01, 100])

    def path_integral(self, wngrid, return_contrib):
        planet_and_silicates, tau = super().path_integral(wngrid, return_contrib)
        blackbody_flux = sum(
            scale * (black_body(wngrid, temperature) / PI)
            for temperature, scale in zip(self._disk_T, self._disk_cste)
        )
        distance_m = self._star.distance * 3.08567758e16
        return planet_and_silicates + blackbody_flux / distance_m**2, tau

    @classmethod
    def input_keywords(cls):
        return ["direct_disk_full", "directimage_disk_full"]
