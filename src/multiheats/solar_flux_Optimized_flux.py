from scipy.io import readsav
#import matplotlib.pyplot as plt
#import pandas as pd
import numpy as np

import multiheats.constants as cst
#it was with normal flux and without 1 was for optimized flux for Enceladus case, so later if you want to use for optimized fluxes then comment "planet"
class SurfFlux:
    """
    Import solar flux and albedos and generate boundary condition.
    change the moon for different fluxs and albedos in moon_filder.py

    """

    def __init__(self,moon) -> None:
        #albedo_path = "../../data/Blackburn_Albedo_Iapetus.txt"
        albedo_path = moon.albedo_path
        #flux_path = "../../data/Absorbed_flux_SATURN_IAPETUS.sav"
        flux_path = moon.flux_path
        self.import_flux(flux_path)
        self.import_albedos(albedo_path)
        self.eps_ir=moon.eps_ir

    def import_flux(self, filepath):
        """
        'tab_flux_sol', 'tab_flux_planet_vis', 'tab_flux_planet_ir'
        Read flux on Japet from idl saved.
        Return array of fluxs for each lat/long.
        """
        file = readsav(filepath)
        #print("hey I read flux file\n\n\n")
        ab_planet=0.342
        av_planet=0.47
        ratio = ab_planet/av_planet

        self.total_fluxs = file["tab_flux_sol"]+ratio*file["tab_flux_planet_vis"]
        #self.total_fluxs = file["tab_flux_sol"]+ratio*file["tab_flux_sat_vis"] #in the optimized flux this name is changed
        print("Shape of flux file",self.total_fluxs .shape)
        self.ir_flux=file["tab_flux_planet_ir"]
        #self.ir_flux=file["tab_flux_sat_ir"]
        self.flux_longs = file["tab_long"]
        self.flux_lats = file["tab_lat"]
        #print("The flux lats are",self.flux_lats)
        self.times = file["tab_time"]
        self.ts=file["time_step"]
        #print("Time step is", file["time_step"])
        #print("The times are ",self.times)
        
    
    def import_albedos(self, filepath):
        """
        Read xls file containing albdos on Japet
        Return array of albedos, and vectors containg lats and longs.
        """
        #df = pd.read_excel(filepath, header=0)
        #albedos = df.to_numpy()
        Alb_data = np.loadtxt(filepath)
        new_alb=np.zeros((181,361))

        new_alb[1:181,0:180]=Alb_data[:,180:360]
        new_alb[1:181,180:360]=Alb_data[:,0:180]

        new_alb[0,:] = new_alb[180,:]

        new_alb[:,360] = new_alb[:,0]
        albedos=new_alb
        # First line is longs
        #longs = list(df)
        #longs[0] = 0
        #self.alb_longs = np.array(longs)
        self.alb_longs = np.arange(-180,181,1)
        # First column is lats
        #self.alb_lats = albedos[:, 0]
        self.alb_lats = np.arange(90,-91,-1)
        self.albedos = albedos

    def get_local_fluxs(self, lat, long):
        ilat = find_nearest(self.flux_lats, lat)
        #print("ilat for flux is",ilat)
        ilong = find_nearest(self.flux_longs, long)
        #print("ilong for flux is",ilong)
        #print("The flux values are", self.total_fluxs[ilat, ilong][0:10])

        return self.total_fluxs[ilat, ilong]
    
    def get_local_ir_fluxs(self, lat, long):
        ilat = find_nearest(self.flux_lats, lat)
        #print("ilat for flux is",ilat)
        ilong = find_nearest(self.flux_longs, long)
        #print("ilong for flux is",ilong)
        #print("The flux values are", self.total_fluxs[ilat, ilong][0:10])

        return self.ir_flux[ilat, ilong]
        

    def get_local_albedos(self, lat, long):
        ilat = find_nearest(self.alb_lats, lat)
        ilong = find_nearest(self.alb_longs, long)
        
        return self.albedos[ilat, ilong]
        
    
    
    def get_mean_Flux(self, lat, long):
        
        alb = self.get_local_albedos(lat, long)
        slr_flux = self.get_local_fluxs(lat, long)
        ir_flux = self.get_local_ir_fluxs(lat, long)
        surf_flux = ((1 - alb) * slr_flux) + (self.eps_ir*ir_flux)
        mean_surf_flux=np.mean(surf_flux)
        print("The avg flux is :",mean_surf_flux)
        return  mean_surf_flux
        
    
    def get_eq_mean_Flux(self, Temp, eps):
        
        T=Temp[:,0]

        eq_flux = (eps*cst.SIGMA)*T**(4)
        return eq_flux.mean()
        #return eq_flux
    
    
    
    
    

    def get_eq_temp(self, lat, long, eps):
        """Get close to eq temp"""
        alb = self.get_local_albedos(lat, long)
        #print("The albedo value read from the map is:",alb, "\n")
       

        #mean_slr_flux = self.get_local_fluxs(lat, long).mean()
        slr_flux = self.get_local_fluxs(lat, long)
        ir_flux=self.get_local_ir_fluxs(lat, long)
        #print("The solar flux value fetched is:", mean_slr_flux, "\n" )
        #mean_surf_flux = (1 - alb) * mean_slr_flux
        surf_flux = ((1 - alb) * slr_flux)+(self.eps_ir*ir_flux)
        #mean_surf_flux=4.10563
        print("the avg flux is :",np.mean(surf_flux))

        temp_eq = (np.mean(surf_flux) /( eps*cst.SIGMA)) ** (0.25)
        return temp_eq

    def get_solar_fluxs(self, lat, long):
        """
        Get flux array for a given lat and long.
        in W/m2
        """
        #itime = find_nearest(self.times, time)
        flux = self.get_local_fluxs(lat, long)
        ir_flux=self.get_local_ir_fluxs(lat, long)
       
        self.alb = (self.get_local_albedos(lat, long)) 

        return ((1 - self.alb) * flux)+ (self.eps_ir*ir_flux)
    
    
    '''These functions are for optimized flux'''
    
    def get_local_fluxs2(self, index):
        
        return self.total_fluxs[index]
    
    def get_local_ir_fluxs2(self, index):
        
        return self.ir_flux[index]
        

    
    
    def get_mean_Flux2(self, lat, long,index):
        
        alb = self.get_local_albedos(lat, long)
        slr_flux = self.get_local_fluxs2(index)
        ir_flux = self.get_local_ir_fluxs2(index)
        surf_flux = ((1 - alb) * slr_flux) + (self.eps_ir*ir_flux)
        mean_surf_flux=np.mean(surf_flux)
        print("The avg flux is :",mean_surf_flux)
        return  mean_surf_flux
    
    

    def get_eq_temp2(self, lat, long, eps, index):
        """Get close to eq temp"""
        alb = self.get_local_albedos(lat, long)
        #print("The albedo value read from the map is:",alb, "\n")
       

        #mean_slr_flux = self.get_local_fluxs(lat, long).mean()
        slr_flux = self.get_local_fluxs2(index)
        ir_flux=self.get_local_ir_fluxs2(index)
        #print("The solar flux value fetched is:", mean_slr_flux, "\n" )
        #mean_surf_flux = (1 - alb) * mean_slr_flux
        surf_flux = ((1 - alb) * slr_flux)+(self.eps_ir*ir_flux)
        #mean_surf_flux=4.10563
        print("the avg flux is :",np.mean(surf_flux))

        temp_eq = (np.mean(surf_flux) /( eps*cst.SIGMA)) ** (0.25)
        return temp_eq

    def get_solar_fluxs2(self, lat, long, index):
        """
        Get flux array for a given lat and long.
        in W/m2
        """
        #itime = find_nearest(self.times, time)
        flux = self.get_local_fluxs2(index)
        ir_flux=self.get_local_ir_fluxs2(index)
       
        self.alb = (self.get_local_albedos(lat, long)) 

        return ((1 - self.alb) * flux)+ (self.eps_ir*ir_flux)
#ir flux???

def find_nearest(array, value, verbose=False):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    if verbose:
        print(f"Input value {value}, taken value {array[idx]}.")
    return idx


if __name__ == "__main__":



    print("This program is used for imports only.")
    # lat, long = 13, 78

    # surf = SurfFlux()
    # times = surf.times
    # fluxs = np.zeros(times.shape[0])

    # for it, time in enumerate(times):
    #     slr_flux, alb = surf.get_flux(time, lat, long)
    #     fluxs[it] = slr_flux

    # fig, ax = plt.subplots()
    # ax.plot(times, fluxs, ".")
    # ax.set_xlabel("Time")
    # ax.set_ylabel("Flux")
    # plt.title(f"Lat {lat}, Long {long}")
    # plt.show()
