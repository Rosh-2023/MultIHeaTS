#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Oct 12 12:18:15 2023

@author: raza
"""
import numpy as np
import os


# Create a dictionary with the parameter names, messages and values
message1="""This file has diffrent parameters and it's values: 
I is inertia in MKS
(depth) is the depth vector in meters
(T_Lat_Long_depth) temperature as function of 3D array having temperature in K at each Latitude, Longitude and Depth position
dr is the spacing in meters across depth which has been defined as MIN(dr obtained with the Fourier modulus with I=I, d_day/10)
Z is the maximum depth in meters and all other variables are self explainatory
          """ 
          
message2="""This file has diffrent parameters and it's values: 
I1 and I2 are the inertia of first and second layers repectively in MKS
(depth) is the depth vector in meters
(T_Lat_Long_depth) means temperature with Latitude, Longitude and Depth
dr1 is the spacing in meters across layer1 which has been defined as MIN(dr obtained with the Fourier modulus with I=I1, d_day1/10,d/10)
dr2 is spacing in meters across layer2 which is defined as MIN(dr obtained with the Fourier modulus with I=I2, d_day2/10)
d is the first layer height in meters
Z1 is the height in meters across which dr1 is applied, defined as max(2*d, 2*d_day1)
Z is the maximum depth in meters and all other variables are self explainatory
          """
#T_Lat_Long_depth=all_output_arrays[d,:,:,:]
#print(T_Lat_Long_depth.shape)

def save_file_mono(depth,temps,DSD,SSD,ini_cond,after_cond,rho,ini_cp,after_cp,p,I,
                   temps_evolution,err_f_evolution,
                   pearson_coeff_evolution,k_times_dT_dx_evolution_at_surface,
                   eq_Flux,mean_surf_flux,endo_heat_flux,
                   time_step,which_lat,which_long,orbit_num,moon,method,comment,save_path):    
    
    data1={"depth":depth,"Temp":temps,
          "diurnal":DSD,
          "seasonal":SSD,
          "ini_cond":ini_cond,
          "after_cond":after_cond,
          "rho":rho,
          "ini_cp":ini_cp,
          "after_cp":after_cp,
          "porosity":p,
          "inertia":I,
          "temps_evolution_ini":temps_evolution,
          "err_f_evolution":err_f_evolution,
          "pearson_coeff_evolution":pearson_coeff_evolution,
          "k_times_dT_dx_evolution_at_surface":k_times_dT_dx_evolution_at_surface,
          "eq_Flux":eq_Flux,
          "mean_surf_flux":mean_surf_flux,
          "endo_heat_flux":endo_heat_flux,
          "time_step":time_step,
          "which_lat":which_lat,
          "which_long":which_long,
          "total_orbit":orbit_num,
          "comment":comment
          }
   
    if method=="Shoshany":
        print("saving monolayer output")
        filename = moon+'_monolayer_I_'+str(int(I))+'_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Shoshany'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data1)
           
            
         
        
    elif method=="Leyrat":
        print("saving monolayer output")
        filename=moon+'_monolayer_I_'+str(int(I))+'_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Leyrat'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data1)

        
        
def save_file_bi(depth,temps,DSDT,DSDB,SSDT,SSDB,d,p1,p2,I1,I2,transition,
                   cond,rho,cp,
                   temps_evolution,err_f_evolution,
                   pearson_coeff_evolution,k_times_dT_dx_evolution_at_surface,
                   eq_Flux,mean_surf_flux,endo_heat_flux,
                   time_step,which_lat,which_long,orbit_num,moon,method,comment,save_path):    
    
    data2={"depth":depth,"Temp":temps,
          "dirunal_top":DSDT,
          "dirunal_bot":DSDB,
          "seasonal_top":SSDT,
          "seasonal_bot":SSDB,
          'd':d,
          "porosity1":p1,
          "porosity2":p2,
          'inertia1':I1,
          'inertia2':I2,
          "transition":transition,
          "cond":cond,
          "rho":rho,
          "cp":cp,
          "temps_evolution_ini":temps_evolution,
          "err_f_evolution":err_f_evolution,
          "pearson_coeff_evolution":pearson_coeff_evolution,
          "k_times_dT_dx_evolution_at_surface":k_times_dT_dx_evolution_at_surface,
          "eq_Flux":eq_Flux,
          "mean_surf_flux":mean_surf_flux,
          "endo_heat_flux":endo_heat_flux,
          "time_step":time_step,
          "which_lat":which_lat,
          "which_long":which_long,
          "total_orbit":orbit_num,
          "comment":comment}
   
    if method=="Shoshany":
        print("saving bilayer output")
        filename=moon+'_bilayer_I1_'+str(int(I1))+'_I2_'+str(int(I2))+'_d_'+str(int(d*100))+'cm_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Shoshany'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data2)
        
        
    elif method=="Leyrat":
        print("saving bilayer output")
        filename=moon+'_bilayer_I1_'+str(int(I1))+'_I2_'+str(int(I2))+'_d_'+str(int(d*100))+'cm_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Leyrat'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data2)

def save_file_multi(depth,temps,DSDS,SSDS,DSDB,SSDB,cond,rho,cp,p,I,
                   temps_evolution,err_f_evolution,
                   pearson_coeff_evolution,k_times_dT_dx_evolution_at_surface,
                   eq_Flux,mean_surf_flux,endo_heat_flux,
                   time_step,which_lat,which_long,orbit_num,moon,method,comment,save_path):    
    
    data3={"depth":depth,"Temp":temps,
          "diurnal_skin_at_surface":DSDS,
          "seasonal_skin_at_surface":DSDB,
          "diurnal_skin_at_bottom":DSDB,
          "seasonal_skin_at_bottom":SSDB,
          "cond":cond,
          "rho":rho,
          "cp":cp,
          "porosity":p,
          "inertia":I,
          "temps_evolution_ini":temps_evolution,
          "err_f_evolution":err_f_evolution,
          "pearson_coeff_evolution":pearson_coeff_evolution,
          "k_times_dT_dx_evolution_at_surface":k_times_dT_dx_evolution_at_surface,
          "eq_Flux":eq_Flux,
          "mean_surf_flux":mean_surf_flux,
          "endo_heat_flux":endo_heat_flux,
          "time_step":time_step,
          "which_lat":which_lat,
          "which_long":which_long,
          "total_orbit":orbit_num,
          "comment":comment}
   
    if method=="Shoshany":
        print("saving multilayer output")
        filename=moon+'_multilayer'+'_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Shoshany'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data3)
        
    elif method=="Leyrat":
        print("saving mltilayer output")
        filename=moon+'_multilayer'+'_Lat'+str(int(which_lat))+'_Long'+str(int(which_long))+'_Leyrat'
        file_name=get_available_filename(save_path, filename)              
        np.savez(file_name, **data3)

        

def get_available_filename(base_path, filename, extension=".npz"):
    # Check if the file already exists
    full_path = os.path.join(base_path, filename + extension)

    # If the file doesn't exist, return the original filename
    if not os.path.exists(full_path):
        return full_path

    # If the file exists, find a new filename by adding a number
    counter = 1
    while True:
        new_filename = f"{filename}_{counter}{extension}"
        full_path = os.path.join(base_path, new_filename)
        
        # Check if the new filename exists
        if not os.path.exists(full_path):
            return full_path

        # Increment the counter for the next iteration
        counter += 1





