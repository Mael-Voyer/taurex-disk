from taurex.model import DirectImageModel
from taurex.constants import PI
from taurex.data.fittable import fitparam, Fittable, derivedparam
from taurex.util.emission import black_body
import h5py
import numpy as np

class DirectImage_Disk_Full_Model(DirectImageModel):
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
                 disk_silicates_T = 500,
                 disk_silicates_cste=1,
                 disk_silicates_size_max = 3e1, # In microns
                 disk_silicates_size_min = 0.001, # In microns
                 number_silicates_parts = 10,
                 silicates_Qext_path = None,
                 silicates_Qscat_path = None,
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
        
        self._disk_silicates_T = disk_silicates_T
        self._disk_silicates_cste = disk_silicates_cste
        self._disk_silicates_size_max = disk_silicates_size_max
        self._disk_silicates_size_min = disk_silicates_size_min
        self._number_silicates_parts = number_silicates_parts
        self._silicates_Qext_path = silicates_Qext_path
        self._silicates_Qscat_path = silicates_Qscat_path
        
        self._silicates_radius_grid, self._silicates_Qext_grid, self._silicates_wn_grid, self._silicates_Qscat_grid = self.load_input_files(silicates_Qext_path, silicates_Qscat_path)

    def load_input_files(self, Qext_path, Qscat_path): 
        grid_file = h5py.File(Qext_path)
        radius_grid = grid_file["radius_grid"][()] # this is in microns 
        Qexts = grid_file["Qext"][()]
        wavenumber_grids = np.sort(grid_file["wavenumber_grid"][()])
        grid_file.close()
        
        grid_file = h5py.File(Qscat_path)
        Qscats = grid_file["Qscat"][()]
        grid_file.close()
            
        return radius_grid, Qexts, wavenumber_grids, Qscats


    @fitparam(param_name='disk_silicates_T', param_latex='$Disk\,silicates_T$',
              default_fit=True, default_bounds=[50, 1000])
    def disk_silicates_T(self):
        """
        Disk temperature in Kelvin
        """
        return self._disk_silicates_T
    @disk_silicates_T.setter
    def disk_silicates_T(self, value):
        self._disk_silicates_T = value
        
    @fitparam(param_name='disk_silicates_cste', param_latex='$Disk\,silicates\,cste$',
              default_fit=True, default_bounds=[0.01, 100])
    def disk_silicates_cste(self):
        """
        Disk constant multiplier to the BB flux
        """
        return self._disk_silicates_cste
    @disk_silicates_cste.setter
    def disk_silicates_cste(self, value):
        self._disk_silicates_cste = value
        
    
    @fitparam(param_name='disk_silicates_size_max', param_latex='$Disk\,silicates\,size\,max$',
              default_fit=True, default_bounds=[0.1, 100])
    def disk_silicates_size_max(self):
        """
        Disk silicates maximum size in microns
        """
        return self._disk_silicates_size_max
    @disk_silicates_size_max.setter
    def disk_silicates_size_max(self, value):
        self._disk_silicates_size_max = value
        
    @fitparam(param_name='disk_silicates_size_min', param_latex='$Disk\,silicates\,size\,min$',
              default_fit=True, default_bounds=[0.001, 10])
    def disk_silicates_size_min(self):
        """
        Disk silicates minimum size in microns
        """
        return self._disk_silicates_size_min
    @disk_silicates_size_min.setter
    def disk_silicates_size_min(self, value):
        self._disk_silicates_size_min = value
        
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
        
    
        
    
    def compute_silicates_disk_emission(self, wngrid, T_sil, disk_silicates_size_max, disk_silicates_size_min,  disk_silicates_cste):
        """
        Computes:
            F_nu = C1 ∫ pi a^2 a^-3.5 Qabs(a, nu) B_nu(T_sil) da
        Parameters
        ----------
        wngrid : array
            Target wavenumber grid.
        T_sil : float
            Silicate temperature [K].
        disk_silicates_size_max : float
            Maximum grain radius [micron].
        disk_silicates_size_min : float
            Minimum grain radius [micron].
        disk_silicates_cste : float
            Multiplicative normalization constant.
        Returns
        -------
        F_nu : array
            Disk emission spectrum on wngrid.
        """
        import numpy as np
        from taurex.util.emission import black_body
        
        a_grid_um = np.logspace(            # This is the gris of grain sizes in microns
            np.log10(disk_silicates_size_min),
            np.log10(disk_silicates_size_max),
            self._number_silicates_parts
        )
        # Same grid in meters for the physical integral
        a_grid_m = a_grid_um * 1e-6
        Qabs_int_2d = np.zeros((len(a_grid_um), len(wngrid)))

        for i, radius_um in enumerate(a_grid_um):
            idx = np.searchsorted(self._silicates_radius_grid, radius_um) - 1
            idx = np.clip(idx, 0, len(self._silicates_radius_grid) - 2)
            
            R1 = self._silicates_radius_grid[idx]
            R2 = self._silicates_radius_grid[idx + 1]

            Q1_arr = np.asarray(self._silicates_Qext_grid[idx])
            Q2_arr = self._silicates_Qext_grid[idx + 1]
            
            Scat1_arr = self._silicates_Qscat_grid[idx]
            Scat2_arr = self._silicates_Qscat_grid[idx + 1]
            
            single_Qext = Q1_arr + (Q2_arr - Q1_arr) * (radius_um - R1) / (R2 - R1)
            single_Qscat = Scat1_arr + (Scat2_arr - Scat1_arr) * (radius_um - R1) / (R2 - R1)
        
            Qabs_radius_interp = single_Qext - single_Qscat  # Assuming Qabs = Qext - Qscat, and we want Qabs

            # Interpolate Qabs from opacity-grid wavenumbers to model wngrid
            Qabs_int_2d[i] = np.interp(
                wngrid,
                self._silicates_wn_grid,
                Qabs_radius_interp[::-1],  # Sored by decreasing wn in the grids
                left=0.0,
                right=0.0
            )

        B = black_body(wngrid, T_sil) / np.pi
        integrand = (
            np.pi
            * a_grid_m[:, None]**2       
            * a_grid_m[:, None]**(-3.5) 
            * Qabs_int_2d
            * B[None, :]
        )

        return disk_silicates_cste * np.trapezoid(integrand, a_grid_m, axis=0)
    
    
    def path_integral(self,wngrid,return_contrib):

        I,_mu,_w,tau = self.evaluate_emission(wngrid,return_contrib)
        self.debug('I: %s',I)

        flux_total = 2.0*PI*sum(I*(_w/_mu))
        self.debug('flux_total %s',flux_total)
        
        planet_final_flux = self.compute_final_flux(flux_total).ravel()
        
        _disk_flux_silicates = self.compute_silicates_disk_emission(wngrid, self._disk_silicates_T,
                                                                  self._disk_silicates_size_max,
                                                                  self._disk_silicates_size_min,
                                                                  self._disk_silicates_cste) / (self._star.distance*3.08567758e16)**2
        
        
        _disk_flux_BB = ( self._disk_cste * (black_body(wngrid, self._disk_T) / PI) ) / (self._star.distance*3.08567758e16)**2

        
        self.debug('Disk flux BB: %s', _disk_flux_BB)
        self.debug('Disk flux silicates: %s', _disk_flux_silicates)
        system_final_flux = planet_final_flux + _disk_flux_BB + _disk_flux_silicates
        self.debug('System final flux: %s', system_final_flux)
        return system_final_flux, tau

    @classmethod
    def input_keywords(self):
        return ['direct_disk_full', 'directimage_disk_full' ]
