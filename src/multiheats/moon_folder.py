#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 27 10:00:08 2023

@author: salman raza
"""

class moons:
        
    def iapetus(self):
        self.moon="Iapetus"
        self.day_period=79.33 * 86400 #in seconds
        self.season_period=29.4*365*86400
        
        #server
        #self.albedo_path="/net/nfs/groupe/dione/Stage_Salman/mheats_model/data/Blackburn_Albedo_Iapetus.txt"
        #self.flux_path="/net/nfs/groupe/dione/Stage_Salman/mheats_model/data/Absorbed_flux_SATURN_IAPETUS.sav"
        
        #Local
        self.albedo_path="/Users/raza/Documents/Thermal model/Multilayer model-Multiheats/data/Blackburn_Albedo_Iapetus.txt"
        self.flux_path="/Users/raza/Documents/Thermal model/Multilayer model-Multiheats/data/Absorbed_flux_SATURN_IAPETUS.sav"
        
        self.gravity=0.223 #m/s2
        self.eps_ir=0.95 #infrared emissivity for saturn
        #self.obs_time=[5.8080493e+08,5.801537e+08]
        #self.obs_index=[27336, 27354, 27370, 27374, 2412, 2420, 2949, 4704, 4706, 4807,5006]
        self.obs_date = ["31DEC2004","01JAN2005","10SEP2007R", "21MAY2018", "28MAY2018", "03JUN2018", "05JUN2018", "29AUG2019",
                        "24JAN2021", "28JAN2021", "31JAN2021", "26JUL2023", 
                        "27JUL2023", "29JUL2023", "30JUL2023", "03SEP2023", "05SEP2023", "23NOV2023"]
        self.obs_index= [15011,15015,17490, 27336, 27354, 27369, 27374, 1109, 2406, 2416, 2424, 4707,
                         4709, 4714, 4717, 4805, 4810, 5009]
    def enceladus(self):
        self.moon="Enceladus"
        self.day_period=1.370218 * 86400 #in seconds
        self.season_period=29.4*365*86400
        self.albedo_path="/home/sraza/Thermal_model/data/Blackburn_Albedo_Enceladus.txt" 
        #self.flux_path="/home/sraza/Thermal_model/data/Absorbed_flux_SATURN_ENCELADUS.sav"
        self.flux_path="/home/sraza/Thermal_model/data/Optimized_new_flux_enceladus.sav"
        self.gravity=0.113
        self.eps_ir=0.95 #infrared emissivity for saturn
        #self.obs_time=373827620.0
        #self.obs_index=[88282] #(Normal flux file- with time step of 49 minutes)
        self.obs_index=[24947,132335] #(for optimized flux - time step of 32 minutes)
        
