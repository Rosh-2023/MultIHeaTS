#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 20 09:45:14 2024

@author: raza
"""

#----------------------IMPORTS----------------------
import time
import numpy as np
from tqdm import tqdm
import scipy.stats as stats

'''
1. First and foremost thing - Which moon ? 
--> Comment/uncomment accordingly line 32/33
Then based on which moon you select the PROFILE and FLUX will be assigned to that moon followingly
'''
from multiheats.moon_folder_two_flux_Enceladus import moons
moon=moons()
#moon.iapetus()
moon.enceladus("Normal") #"Normal"/"Optimized"
print("Running simulations for ",moon.moon, "\n")
'''
2. Secondly, how you want to generate the profile 
--> to generate with Porosity - import from "multiheats.create_profiles_with_porosity"
--> to generate with Inertia - import from "multiheats.create_profiles_with_inertia"
'''
from multiheats.create_profiles_with_porosity import Profile 
#from multiheats.create_profiles_with_inertia import Profile 

prof = Profile(moon)

'''
3. Based on the moon you chose, it will assign fluxs to "surf"
'''
from multiheats.solar_flux import SurfFlux
surf = SurfFlux(moon)  
prof.ts=surf.ts #it's the time-step assigned to profile to check Fourier modulus, used in profile script

'''
4. Want to add endogenic heat source? - 
it will define the bottom boundary condition for the solver ("prof.bc_bottom" )
--> =0, means no heat source, put the value, if you wish to add endogenic heat 
'''
#endo_heat=[0,-0.05,-0.1,-0.3,-0.5]
endo_heat=[0.0]#-0.5,1.02155630e-05 0.007116279503482145

''' 
5. Want to run for lat/long grid or just one point?
--> Change the Lats and Longs list. 
'''
Lat_vector = surf.flux_lats  # It's for whole grid
Long_vector = surf.flux_longs    # It's for whole grid
Lats=[-60.0]#Lat_vector[2:3]
Longs=[150.0]#Long_vector[20:21]
'''Lats=[-60.0] # south pole terrain for enceladus (-60,150), (-75,90)
Longs=[150.0] #Day point for Iapetus (10,150), night point (10,-10)
'''
model_long=[-30.5516,0.489,30.515,60.528,90.505,120.415,150.406]
model_lat=[-49.0661,-59.64,-63.342,-64.4604,-62.9633,-58.7933,-48.6381]
lat_long_model=np.array((model_lat,model_long)).T

'''
6. For which porosity ?
'''
porosities=[0.0]#,0.40,0.60,0.90]#0.90, (0.90,0.01) (0.90,0.88), (0.05,0.01), (0.70,0.50)

'''
6. No. of orbits?
-->"ini_orbits" is initial number of orbits it will run to re-initialize
-->"tot_orbits" is total number of orbits it will run for
'''

tot_orbits=150 #hey tell me no. of orbits you want to run for
ini_orbits=5 #to re-initialize parameters after ini_orbits

'''
7. Save files ?
--> change your saving directory and 
What are the things you want to save - you can make changes in last lines of this script
'''
save_path="/Users/raza/Documents/Thermal model/Multilayer model-Multiheats/Outputs/"

#SERVER
#save_path="/data/sraza/Thermal_model/"

'''
8. Do you want (t dependent or t independent)
--> if t dependent then : t_dependency=True
'''
t_dependency = False



from multiheats.solvers import  ImplicitSolver
import multiheats.visualise as visu


#calling function to plot cp,rho,k etc
def plot_prop():
    if prof.key=="mono":
        visu.plot_properties_mono(prof.spaces,prof.rho,"Density",' (Kg/m3)',prof.I,prof.p,prof.method)
        visu.plot_properties_mono(prof.spaces,prof.cond,"Conductivity",' (W/m/K)',prof.I,prof.p,prof.method)
        visu.plot_properties_mono(prof.spaces,prof.cp,"Cp",' (J/Kg/K)',prof.I,prof.p,prof.method)
    elif prof.key=="bi":
        #visu.plot_spaces_bi(prof.spaces,prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
        visu.plot_properties_bi(prof.spaces,prof.rho,"Density",' (Kg/m3)',prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
        visu.plot_properties_bi(prof.spaces,prof.cond,"Conductivity",' (W/m/K)',prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
        visu.plot_properties_bi(prof.spaces,prof.cp,"Cp",' (J/Kg/K)',prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
        visu.plot_properties_bi(prof.spaces,100*prof.p,"Porosity",' (%)',prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
        visu.plot_properties_bi(prof.spaces,prof.I,"Inertia",' (MKS)',prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.interface,prof.transition,prof.method)
    elif prof.key=="multi":         
         visu.plot_properties_multi(prof.spaces,prof.rho,"Density",'(Kg/m3)',prof.method)
         visu.plot_properties_multi(prof.spaces,prof.cond,"Conductivity",'(W/m/K)',prof.method)
         visu.plot_properties_multi(prof.spaces,prof.cp,"Cp",'(J/Kg/K)',prof.method)
         visu.plot_properties_multi(prof.spaces,prof.I,"Inertia",'(MKS)',prof.method)
         visu.plot_properties_multi(prof.spaces,prof.p,"Porosity",'(Dimensionless)',prof.method)
 
def find_nearest(array, value, verbose=False):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    if verbose:
        print(f"Input value {value}, taken value {array[idx]}.")
    return idx
#---------------MAIN--------------------------------
np.set_printoptions(threshold=np.inf)       
times = surf.times[:]
nt = times.shape[0]
#dt = np.diff(times)
dts=np.ones((nt))
dts=dts*surf.ts
#dts[0]=np.mean(dt)
#dts[1:]=dt

obs_index=moon.obs_index
nobs=int(len(obs_index))
npoints_per_day=int(moon.day_period/surf.ts)+1 #i.e = 60 for optimized flux i.e 32 minutes ts


#For different endogenic heat fluxes
T_ini=50.0
for endo_flux in endo_heat:
    prof.bc_bottom = endo_flux        
    #For different Inertia/porosity 
    for poro in porosities:
        
        prof.monolayer_spaces_nx("Shoshany", poro, T_ini)
        ndepth=prof.spaces.shape[0]
        print("Nz:",ndepth)
        temps_matrix = np.zeros((int(len(Lats)),nobs,npoints_per_day,ndepth))
        #print(temps_matrix.shape) 
        for i in range(int(len(Lats))):
            Lat=Lats[i]
            Long=Longs[i]
            
            print('calculatin for', Lat,Long) 
            start_time = time.time()                    
            # Get Initial Temperature i.e. equilibrium temp
            temp_eq = surf.get_eq_temp(Lat, Long, prof.eps)
            print("T_eq is:", temp_eq) 
            
            #cond1,cp1,rho1,I1=prof.cond,prof.cp,prof.rho,prof.I 
            #plot_prop()
            
                                
            prof.temp=(-prof.bc_bottom/prof.cond)*prof.spaces + temp_eq
            #print(prof.temp)
            #cond2,cp2,rho2,I2,Tini_1=prof.cond,prof.cp,prof.rho,prof.I,prof.temp
            #plot_prop()
            
                                
            temps = np.zeros((nt, prof.nx))
            solar_flux = -surf.get_solar_fluxs(Lat, Long)
            solar_fluxs=np.zeros((times.shape[0]+1))
            solar_fluxs[-1]=solar_flux[0]
            solar_fluxs[0:-1]=solar_flux
            #print("tf0 is",solar_fluxs[0])
           
            solver = ImplicitSolver(prof)
            
            mean_surface_flux=surf.get_mean_Flux(Lat, Long)
            #print("Mean surface flux",mean_surface_flux)
            
            temps_evolution=np.zeros((int(tot_orbits),prof.nx)) #strore temp at each orbits
            err_f_evolution=np.zeros((tot_orbits))
            pearson_coeff_evolution=np.zeros((tot_orbits))
            
            k_times_dT_dx_evolution_at_surface=np.zeros((tot_orbits))
            k_times_dT_dx = np.zeros((nt, prof.nx-1))
            
            idx_1m=find_nearest(prof.spaces,1.0)
            print("value of 50 cm index is",idx_1m)
            k_times_dT_dx_evolution_throughout_1m = np.zeros((tot_orbits,idx_1m))
            k_times_dT_dx_evolution_through_1m_avg = np.zeros((tot_orbits))
            
            eq_Flux=np.zeros((tot_orbits))
            
            #print("Computing temperature evolution...for Lat =",Lat, "and Long =", Long, "for the porosity of",  poro1,"/",poro2, "regolith thickness of ", d,  "m and endogenic heat flux = ", prof.bc_bottom,"\n\n\n" )
            
            orbit=0
            while  orbit<ini_orbits:
                
                for it in tqdm(range(times.shape[0])):
                    
                    prof.temp = solver.implicit_scheme(dts[it], solar_fluxs[it+1])
                    
                    temps[it] = prof.temp
                    
                    k_times_dT_dx[it,:]=prof.cond[1]*(np.diff(prof.temp)/np.diff(prof.spaces))
                    
                    #print(prof.temp[0:10])
                    if np.min(temps[it])<0: #check
                        index=np.where((temps[it]<0))
                        print("Negative temperatures are : ",temps[it][index])
                        print("depth at which T neg. are:",prof.spaces[index])
                        print(it)
                        breakpoint()
                    if t_dependency==True:
                        solver.need_update = True
                        prof.T_depnd_prof(prof.temp)
                        solver = ImplicitSolver(prof)
                    else:
                        solver.temp = prof.temp
                        solver.need_update = False    
                    
                    #total_time=total_time+surf.ts
                  
                                    
                temps_evolution[orbit,:]=temps[obs_index[0],:]
                k_times_dT_dx_evolution_at_surface[orbit]=np.mean(k_times_dT_dx[:,0]) 
                
                for idx_in_1m in range(idx_1m):
                    k_times_dT_dx_evolution_throughout_1m[orbit,idx_in_1m]=np.mean(k_times_dT_dx[:,idx_in_1m])
                k_times_dT_dx_evolution_through_1m_avg[orbit] = np.mean(k_times_dT_dx_evolution_throughout_1m[orbit,:])   
                
                
                eq_Flux[orbit]=surf.get_eq_mean_Flux(temps, prof.eps)
               
                
                err_f=abs((mean_surface_flux  - (eq_Flux[orbit]-k_times_dT_dx_evolution_at_surface[orbit]))/mean_surface_flux)
                r_pearson, P_value= stats.pearsonr(temps[0,:], temps[-1,:]) 
                
                err_f_evolution[orbit]=err_f             
                pearson_coeff_evolution[orbit]=r_pearson
                
                orbit=orbit+1
                
                #print('Total time after', orbit, 'orbits is {:.7e}'.format(total_time),'\n')

            temp_avg_after_5_orbits=np.mean(temps[:,0])
            
            print("new T_eq after 5 orbits is:",temp_avg_after_5_orbits)            
            print("The difference between  t_eq and new_t_eq",temp_avg_after_5_orbits-temp_eq,"\n")
            
            prof.temp = (-prof.bc_bottom/prof.cond)*prof.spaces + temp_avg_after_5_orbits
            #cond3,cp3,rho3,I3,Tini_2=prof.cond,prof.cp,prof.rho,prof.I,prof.temp
            #plot_prop()
            
            
            solver = ImplicitSolver(prof)
            
            temps = np.zeros((nt, prof.nx))
            Tolerance_T=10**-4
            Tolerance_F=10**-3 
            err_f=1.0
            r_pearson=0.0
            err_f_abs=1.0
            err_T=1.0
        
            
            while (((err_f>Tolerance_F and err_f_abs>Tolerance_F) or err_T>Tolerance_T or r_pearson<0.999) and orbit<tot_orbits):
            #while ((err_f>Tolerance or r_pearson<0.999) and orbit<tot_orbits):    
                for it in tqdm(range(times.shape[0])):
                    
                    prof.temp = solver.implicit_scheme(dts[it], solar_fluxs[it+1])
                    temps[it] = prof.temp
                    
                    k_times_dT_dx[it,:]=prof.cond[1]*(np.diff(prof.temp)/np.diff(prof.spaces))
                                        
                    if t_dependency==True:
                        solver.need_update = True
                        prof.T_depnd_prof(prof.temp)
                        solver = ImplicitSolver(prof)
                    else:
                        solver.temp = prof.temp
                        solver.need_update = False
                        
                k_times_dT_dx_evolution_at_surface[orbit]=np.mean(k_times_dT_dx[:,0])                
                eq_Flux[orbit]=surf.get_eq_mean_Flux(temps, prof.eps)
                temps_evolution[orbit,:]=temps[obs_index[0],:]
                
                for idx_in_1m in range(idx_1m):
                    k_times_dT_dx_evolution_throughout_1m[orbit,idx_in_1m]=np.mean(k_times_dT_dx[:,idx_in_1m])
                k_times_dT_dx_evolution_through_1m_avg[orbit] = np.mean(k_times_dT_dx_evolution_throughout_1m[orbit,:])   
                
                
                err_f=abs((mean_surface_flux  - (eq_Flux[orbit]-k_times_dT_dx_evolution_at_surface[orbit]))/mean_surface_flux)
                err_f_abs=abs(((eq_Flux[orbit]-k_times_dT_dx_evolution_at_surface[orbit])-(eq_Flux[orbit-1]-k_times_dT_dx_evolution_at_surface[orbit-1]))/(eq_Flux[orbit-1]-k_times_dT_dx_evolution_at_surface[orbit-1]))
                err_T=max(abs((temps_evolution[orbit,:]-temps_evolution[orbit-1,:])/temps_evolution[orbit-1,:]))
                r_pearson, P_value= stats.pearsonr(temps[0,:], temps[-1,:])
                
                err_f_evolution[orbit]=err_f
                pearson_coeff_evolution[orbit]=r_pearson
                
                
                orbit=orbit+1
                print("After",orbit, "orbits : ")
                print("Flux error =   ",err_f)
                print("Abs Flux error =   ",err_f_abs)
                print("T error =   ",err_T)
                print("Pearson coefficient =  ",r_pearson)
                print("Temperature at surface =  ",temps[obs_index,0])
                print("Temperature at maximum depth =  ",temps[obs_index,-1], '\n')
                
            print("Visualisation....\n\n\n")
            
            for i_obs_idx in range(len(obs_index)):
                obs_idx=obs_index[i_obs_idx]
                temps_2save=temps[obs_idx-int(npoints_per_day/2):obs_idx+int(npoints_per_day/2)]
                temps_matrix[i,i_obs_idx,:,:]=temps_2save
                
              
            temps=temps_matrix[i,1,int(npoints_per_day/2),:]
            #temps_matrix[i,:]=temps
            if prof.key=="mono":
                visu.Monolayer_temp_plot_at_specfic_time(prof.spaces, temps,
                                                      prof.diurnal_skin_depth,
                                                      prof.seasonal_skin_depth,
                                                      Lat, Long, 
                                                      prof.I,prof.p,prof.method)
                visu.dt_dx_plot_at_specfic_time(prof.spaces,temps,#,prof.cond[1:]
                                                      prof.diurnal_skin_depth,
                                                      prof.seasonal_skin_depth,
                                                      Lat, Long, 
                                                      prof.I,prof.p,prof.method)
            elif prof.key=="bi":
                visu.Bilayer_temp_plot_at_specfic_time(prof.spaces,temps,prof.interface,
                                                      prof.diurnal_skin_depth_top,
                                                      prof.diurnal_skin_depth_bot,
                                                      prof.seasonal_skin_depth_top,
                                                      prof.seasonal_skin_depth_bot, Lat, Long, 
                                                      prof.I[0],prof.I[-1],prof.p[0],prof.p[-1],prof.transition,prof.method)
            elif prof.key=="multi":
                visu.multilayer_temp_plot_at_specfic_time(prof.spaces,temps, Lat, Long,prof.method)
                
           

            
            
            end_time = time.time()  # end timing
            Execution_time= "{:.4f}".format((end_time - start_time)/60)
            print('Execution time:',Execution_time , 'minutes')
              
               
        data={"depth":prof.spaces,"temps_matrix":temps_matrix,
                  "endo_heat_flux":prof.bc_bottom,
                  #"porosity1":prof.p1,
                  #"porosity2":prof.p2,
                  "porosity":prof.p,
                  #"interface":prof.interface,
                  #"transition":prof.transition,
                  "time_step":surf.ts,
                  "Lats":Lats,
                  "Longs":Longs,#,"Longs":Long,
                  "cond":prof.cond,"rho":prof.rho,"cp":prof.cp,
                  #"Inertia1":prof.I1,
                  #"Inertia2":prof.I2,
                  "Inertia":prof.I,
                  "diurnal_skin_depth":prof.diurnal_skin_depth,
                  "seasonal_skin_depth":prof.seasonal_skin_depth,
                  #"diurnal_skin_depth_bot":prof.diurnal_skin_depth_bot,
                  #"seasonal_skin_depth_bot":prof.seasonal_skin_depth_bot,
                  
                  #"cond1":cond1, "cp1":cp1,"rho1":rho1,"I1":I1,"Tini_1":Tini_1,
                  #"cond2":cond2, "cp2":cp2,"rho2":rho2,"I2":I2,"Tini_2":Tini_2,
                  #"cond3":cond3, "cp3":cp3,"rho3":rho3,"I3":I3,                            
                  #"temps_evolution":temps_evolution,
                  "eq_Flux":eq_Flux,#"err_f_evolution":err_f_evolution,
                  #"pearson_coeff_evolution":pearson_coeff_evolution,
                  "k_times_dT_dx_evolution_at_surface":k_times_dT_dx_evolution_at_surface,
                  "mean_surface_flux":mean_surface_flux,
                  #"total_orbits":orbit,
                  "moon":moon.moon,"method":prof.method,
                  "Index_obs":moon.obs_index,
                  "Execution_time_minutes":Execution_time}
            
        if t_dependency==True:
            filename=moon.moon+'_T_dep_monolayer_p_'+str(int(100*poro))+'_endo_flux'+str(int(-100*prof.bc_bottom))+'_Shoshany_Tini_'+str(int(T_ini))+'K.npz'
                
        else:
            filename=moon.moon+'_monolayer_p_'+str(int(100*poro))+'_endo_flux'+str(int(-1000*prof.bc_bottom))+'_Shoshany_Tini_'+str(int(T_ini))+'K.npz'
                
        np.savez(save_path+filename, **data)
        print('File saved \n\n\n')
