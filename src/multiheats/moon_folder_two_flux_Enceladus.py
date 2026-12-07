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
        self.albedo_path="/Users/raza/Documents/MultIHeaTS/data/Blackburn_Albedo_Iapetus.txt"
        self.flux_path="/Users/raza/Documents/MultIHeaTS/data/Absorbed_flux_SATURN_IAPETUS.sav"
        self.gravity=0.223 #m/s2
        self.eps_ir=0.95 #infrared emissivity for saturn
        #self.obs_time=[5.8080493e+08,5.801537e+08]
        #self.obs_index=[27336, 27354, 27370, 27374, 2412, 2420, 2949, 4704, 4706, 4807,5006]
        self.obs_date = ["31DEC2004","01JAN2005","10SEP2007R", "21MAY2018", "28MAY2018", "03JUN2018", "05JUN2018", "29AUG2019",
                        "24JAN2021", "28JAN2021", "31JAN2021", "26JUL2023", 
                        "27JUL2023", "29JUL2023", "30JUL2023", "03SEP2023", "05SEP2023", "23NOV2023"]
        self.obs_index= [15011,15015,17490, 27336, 27354, 27369, 27374, 1109, 2406, 2416, 2424, 4707,
                         4709, 4714, 4717, 4805, 4810, 5009]
    def enceladus(self,which_flux):
        self.moon="Enceladus"
        self.day_period=1.370218 * 86400 #in seconds
        self.season_period=29.4*365*86400
        
        '''
        We took the value of 0.81 from Howett et al. 
        Other values from Cassini VIMS = 0.85 ± 0.11 (Pitman et al 2010) and  
        from Cassini and Hubble Space Telescope observation = 0.76 ± 0.03  (Li et al 2023)
        '''
        self.albedo_path="/Users/raza/Documents/MultIHeaTS/data/Blackburn_Albedo_Enceladus.txt" #Blackburn_Albedo_Enceladus,Blackburn_Albedo_Enceladus_Li,Blackburn_Albedo_Enceladus_Pitman
        #self.flux_path="../../data/Absorbed_flux_SATURN_ENCELADUS.sav"
        if which_flux=="Normal":
            #LOCAL COMPUTER
            self.flux_path="/Users/raza/Documents/MultIHeaTS/data/Absorbed_flux_SATURN_ENCELADUS.sav"
            
            #1. "2032 FEB 19 00:31:46.598" (SPT Summer solstice- equivalent - 2062)
            #2. "2009 AUG 15 00:25:49.135" (SPT Automnal equinox)
            #3. "2011 NOV 06 05:00:28.344" (Cassini E16 obs time)
            #4. "2017 MAY 15 00:21:24.109" (SPT Winter solstice - equivalent - 2046)
            #5. "2025 MAY 01 00:30:46.448" (SPT Vernal Equinox)
            self.obs_date = ["2032 FEB 19 00:31:46.598","2009 AUG 15 00:25:49.135","2011 NOV 06 05:00:28.344",
                             "2017 MAY 15 00:21:24.109","2025 MAY 01 00:30:46.448"]
            self.obs_index=[304565,64546,88282,147150,232031] #(Normal flux file- with time step of 49 minutes)
            
        elif which_flux=="Optimized":
            self.flux_path="/Users/raza/Documents/MultIHeaTS/data/Optimized_new_flux_enceladus.sav"
            #'2005 FEB 17 11:13:13.287', 2011 NOV 06 04:41:35.874 
            self.obs_index=[24947,132335] #(for optimized flux - time step of 32 minutes)
            
            
        self.gravity=0.113
        self.eps_ir=0.95 #infrared emissivity for saturn
        #self.obs_time=373827620.0
        
        
        
        

