#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jun 12 14:53:55 2024

@author: raza
"""

from scipy.io import readsav
#import matplotlib.pyplot as plt
#import pandas as pd
import numpy as np

import multiheats.constants as cst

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
        #self.total_fluxs = file["tab_flux_sol"]+file["tab_flux_planet_vis"]
        total_flux = file["tab_flux_sol"]+file["tab_flux_planet_vis"]
        
        ir_fluxs=file["tab_flux_planet_ir"]
        #self.ir_flux=file["tab_flux_planet_ir"]
        self.flux_longs = file["tab_long"]
        #self.flux_lats = file["tab_lat"]
        self.flux_lats = [-90., -75.,-70.,-65., -60.,-55.,-50., -45., -30., -15.,   0.,  15.,  30.,  45.,  60.,
                75.,  90.]
        n=2
        total_fluxs=np.zeros((n*2+total_flux.shape[0],total_flux.shape[1],total_flux.shape[2]))
        total_fluxs[0:2,:,:]=total_flux[0:2,:,:]
        total_fluxs[2,:,:]=total_flux[1,:,:]+(1/(n+1)*(total_flux[2,:,:]-total_flux[1,:,:]))
        total_fluxs[3,:,:]=total_flux[1,:,:]+(2/(n+1)*(total_flux[2,:,:]-total_flux[1,:,:]))
        total_fluxs[4,:,:]=total_flux[2,:,:]
        total_fluxs[5,:,:]=total_flux[2,:,:]+(1/(n+1)*(total_flux[3,:,:]-total_flux[2,:,:]))
        total_fluxs[6,:,:]=total_flux[2,:,:]+(2/(n+1)*(total_flux[3,:,:]-total_flux[2,:,:]))       
        total_fluxs[7:,:,:]=total_flux[3:,:,:]
        self.total_fluxs=total_fluxs
        
        ir_flux=np.zeros((n*2+ir_fluxs.shape[0],ir_fluxs.shape[1],ir_fluxs.shape[2]))
        ir_flux[0:2,:,:]=ir_fluxs[0:2,:,:]
        ir_flux[2,:,:]=ir_fluxs[1,:,:]+(1/(n+1)*(ir_fluxs[2,:,:]-ir_fluxs[1,:,:]))
        ir_flux[3,:,:]=ir_fluxs[1,:,:]+(2/(n+1)*(ir_fluxs[2,:,:]-ir_fluxs[1,:,:]))
        ir_flux[4,:,:]=ir_fluxs[2,:,:]
        ir_flux[5,:,:]=ir_fluxs[2,:,:]+(1/(n+1)*(ir_fluxs[3,:,:]-ir_fluxs[2,:,:]))
        ir_flux[6,:,:]=ir_fluxs[2,:,:]+(2/(n+1)*(ir_fluxs[3,:,:]-ir_fluxs[2,:,:]))       
        ir_flux[7:,:,:]=ir_fluxs[3:,:,:]
        self.ir_flux=ir_flux
        
        print("Shape of flux file",self.total_fluxs .shape)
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
#ir flux???

def find_nearest(array, value, verbose=False):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    if verbose:
        print(f"Input value {value}, taken value {array[idx]}.")
    return idx
