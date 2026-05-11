from taurex.model import DirectImageModel
from taurex.constants import PI
from taurex.data.fittable import fitparam, Fittable, derivedparam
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
    
    disk_T : float, optional
        Temperature of the disk in Kelvin, default = 500 K
    disk_cste : float, optional
        Constant multiplier to the BB flux, default = 1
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
                 disk_T = 500,
                 disk_cste=1,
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
        
        self._disk_T = disk_T
        self._disk_cste = disk_cste



    @fitparam(param_name='disk_T', param_latex='$Disk_T$',
              default_fit=True, default_bounds=[50, 1000])
    def disk_T(self):
        """
        Disk temperature in Kelvin
        """
        return self._disk_T
    @disk_T.setter
    def disk_T(self, value):
        self._disk_T = value
        
    @fitparam(param_name='disk_cste', param_latex='$Disk_{cste}$',
              default_fit=True, default_bounds=[0.01, 100])
    def disk_cste(self):
        """
        Disk constant multiplier to the BB flux
        """
        return self._disk_cste
    @disk_cste.setter
    def disk_cste(self, value):
        self._disk_cste = value
        
    
    def path_integral(self,wngrid,return_contrib):

        I,_mu,_w,tau = self.evaluate_emission(wngrid,return_contrib)
        self.debug('I: %s',I)

        flux_total = 2.0*PI*sum(I*(_w/_mu))
        self.debug('flux_total %s',flux_total)
        
        planet_final_flux = self.compute_final_flux(flux_total).ravel()
        
        _disk_flux = ( self._disk_cste * (black_body(wngrid, self._disk_T) / PI) ) / (self._star.distance*3.08567758e16)**2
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
