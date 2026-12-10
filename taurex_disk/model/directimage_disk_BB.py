from taurex.model import DirectImageModel
from taurex.constants import PI
import numpy as np
from taurex.util.emission import black_body


class DirectImage_Disk_BB_Model(DirectImageModel):
    """
    A forward model for direct imaging of exo-planets

    Parameters for the Direct Image model
    ----------

    planet: :class:`~taurex.data.planet.Planet`, optional
        Planet model, default planet is Jupiter

    star: :class:`~taurex.data.stellar.star.Star`, optional
        Star model, default star is Sun-like

    pressure_profile: :class:`~taurex.data.profiles.pressure.pressureprofile.PressureProfile`, optional
        Pressure model, alternative is to set ``nlayers``, ``atm_min_pressure``
        and ``atm_max_pressure``

    temperature_profile: :class:`~taurex.data.profiles.temperature.tprofile.TemperatureProfile`, optional
        Temperature model, default is an :class:`~taurex.data.profiles.temperature.isothermal.Isothermal`
        profile at 1500 K

    chemistry: :class:`~taurex.data.profiles.chemistry.chemistry.Chemistry`, optional
        Chemistry model, default is
        :class:`~taurex.data.profiles.chemistry.taurexchemistry.TaurexChemistry` with
        ``H2O`` and ``CH4``

    nlayers: int, optional
        Number of layers. Used if ``pressure_profile`` is not defined.

    atm_min_pressure: float, optional
        Pressure at TOA. Used if ``pressure_profile`` is not defined.

    atm_max_pressure: float, optional
        Pressure at BOA. Used if ``pressure_profile`` is not defined.

    ngauss: int, optional
        Number of gaussian quadrature points, default = 4
        
    Parameters for the Disk component of the model
    ----------
    
    disk_T, disk_cste : float or sequence of floats
        Temperatures (K) and flux multipliers, paired in component order.
        A scalar initializes every component to the same value.
    disk_T_share, disk_cste_share : bool
        Tie the corresponding values across all components during retrieval.
        Supply a scalar or equal initial values for a tied parameter.
    """

    def __init__(self,
                 planet=None,
                 star=None,
                 pressure_profile=None,
                 temperature_profile=None,
                 chemistry=None,
                 nlayers=100,
                 atm_min_pressure=1e-4,
                 atm_max_pressure=1e6,
                 ngauss=4,
                 disk_T=500,
                 disk_cste=1,
                 disk_T_share=False,
                 disk_cste_share=False,
                 ):
        super().__init__(planet,
                         star,
                         pressure_profile,
                         temperature_profile,
                         chemistry,
                         nlayers,
                         atm_min_pressure,
                         atm_max_pressure,
                         ngauss=ngauss)
        
        temperatures = np.atleast_1d(np.asarray(disk_T, dtype=float))
        scales = np.atleast_1d(np.asarray(disk_cste, dtype=float))
        if temperatures.ndim != 1 or scales.ndim != 1:
            raise ValueError("disk_T and disk_cste must be scalars or 1-D lists")
        if temperatures.size == scales.size == 0:
            self._disk_T, self._disk_cste = temperatures, scales
            return
        count = max(temperatures.size, scales.size)
        if any(values.size not in (1, count) for values in (temperatures, scales)):
            raise ValueError("disk_T and disk_cste must have matching lengths or one value")
        self._disk_T = np.broadcast_to(temperatures, (count,)).copy()
        self._disk_cste = np.broadcast_to(scales, (count,)).copy()
        self._register_component_parameters("disk_T", self._disk_T, disk_T_share, [50, 1000])
        self._register_component_parameters("disk_cste", self._disk_cste, disk_cste_share, [0.01, 100])

    def _register_component_parameters(self, name, values, shared, bounds):
        if shared and not np.all(values == values[0]):
            raise ValueError(f"{name}_share requires equal initial {name} values")
        for index in range(1 if shared else len(values)):
            suffix = "" if len(values) == 1 else ("_share" if shared else f"_{index + 1}")

            def read(model, index=index):
                return values[index]

            def write(model, value, index=index):
                if shared:
                    values[:] = value
                else:
                    values[index] = value

            self.add_fittable_param(name + suffix, name + suffix, read, write,
                                    "linear", True, bounds)

    def path_integral(self,wngrid,return_contrib):

        I,_mu,_w,tau = self.evaluate_emission(wngrid,return_contrib)
        self.debug('I: %s',I)

        flux_total = 2.0*PI*sum(I*(_w/_mu))
        self.debug('flux_total %s',flux_total)
        
        planet_final_flux = self.compute_final_flux(flux_total).ravel()
        
        distance_squared = (self._star.distance * 3.08567758e16) ** 2
        _disk_flux = sum(scale * (black_body(wngrid, temperature) / PI)
                         for temperature, scale in zip(self._disk_T, self._disk_cste))
        _disk_flux /= distance_squared
        self.debug('Disk flux: %s', _disk_flux)
        system_final_flux = planet_final_flux + _disk_flux
        self.debug('System final flux: %s', system_final_flux)
        return system_final_flux, tau

    
    
    def compute_final_flux(self, f_total):
        star_distance_meters = self._star.distance*3.08567758e16
        planet_radius = self._planet.fullRadius
        
        return ((f_total * (planet_radius**2)) / ((star_distance_meters**2))) 



    @classmethod
    def input_keywords(self):
        return ['direct_disk_bb', 'directimage_disk_bb' ]
