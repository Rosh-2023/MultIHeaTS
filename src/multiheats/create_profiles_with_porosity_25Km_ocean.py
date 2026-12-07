#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 16:16:53 2023

@author: raza
"""

#from sympy import Symbol, sqrt, Eq, nsolve
#from scipy.optimize import fsolve
#from scipy.optimize import root_scalar
import numpy as np



class Profile:

    def __init__(self,moon) -> None:
        self.eps = 1.0 #Emissivity
        self.season_period=moon.season_period
        self.day_period=moon.day_period
        self.gravity=moon.gravity
        
    def monolayer_spaces_nx(self,method,p,ini_Klinger_temp):
        self.key="mono"
        self.method=method
        rho,k,cp=self.bulk_params(ini_Klinger_temp)
        if method=="Shoshany":
            self.cond,self.rho,self.cp, self.I= effective_params_from_porosity_Soshany(p,k,rho,cp)
            print("Inertia at surface is",self.I)
            
        elif method=="Leyrat":
            self.cond,self.rho,self.cp, self.I= effective_params_from_porosity_Leyrat(p,k,rho,cp)
            print("Inertia at surface is",self.I)
        
        self.seasonal_skin_depth=self.seasonal_skin(self.cond,self.rho,self.cp)
        self.diurnal_skin_depth=self.thermal_skin(self.cond,self.rho,self.cp)
        #self.max_depth=10*(self.seasonal_skin_depth)
        self.max_depth=10000.0
        fourier_modulus_spacing=self.depth_increment(self.cond,self.rho,self.cp)
        self.dr=min(fourier_modulus_spacing,self.diurnal_skin_depth/10)
        
        #self.spaces=np.arange(0,self.max_depth+self.dr,self.dr)
        self.Z1=2*self.seasonal_skin_depth
        N1=int(self.Z1/self.dr)
        space1=np.linspace(0,self.Z1,N1)
        self.spaces1=space1
        
        # N2=int((self.max_depth-self.Z1)/(350*self.dr)) #35 in case of 2 Km
        # space2=np.linspace(self.Z1,self.max_depth,N2)
        space2=np.arange(self.Z1,self.max_depth-5000,4.0)
        
        self.spaces2=space2[1:]
        
        space3=np.linspace(space2[-1],self.max_depth,10)
        self.spaces3=space3[1:]
        
        
        self.spaces=np.concatenate((self.spaces1,self.spaces2,self.spaces3))
        #self.spaces = np.linspace(0,2000,20000)
        self.nx=self.spaces.shape[0]
        self.p=p*np.ones(self.nx)
        self.cond=np.full(self.nx, self.cond)
        self.rho=np.full(self.nx, self.rho)
        self.cp=np.full(self.nx, self.cp)
        
        print("N1 is",N1)
        print("N2 is",self.spaces2.shape[0])
        print("N3 is",self.spaces3.shape[0])
        print("Nx =", self.spaces.shape[0])
        print("dr is",self.dr)
        print("diurnal skin depth =", "{:.4f}".format(self.diurnal_skin_depth))
        print("seasonal skin depth =", "{:.4f}".format(self.seasonal_skin_depth))
        print("fourier modulus spacing =", "{:.4f}".format(fourier_modulus_spacing))
        print("total depth is",self.spaces[-1])
        self.qheat = np.full(self.nx, 0)
        
        
    def bulk_params(self,T):
        self.rho_bulk=918
        self.k_bulk=5.67/T*100.0 #W/m/K
        self.CP = (7.49*0.001*T+0.09)*1000.0 #bulk heat capacity (Jkg-1K-1) Klinger 1981 (eq. 4)
        return self.rho_bulk, self.k_bulk, self.CP    
   
    def T_depnd_prof(self,T):
        """
        Generate the monolayer surface profile.
        PARAMS:
            cond - Conductivity (W.m-1.K-1)
            rho - Density (kg.m-3)
            cp - Heat capacity (J.kg-1.K-1)
        """
        
        
        rho,k,cp=self.bulk_params(T)
        
        if self.method=="Shoshany":
            self.cond,self.rho,self.cp, self.I = effective_params_from_porosity_Soshany(self.p,k,rho,cp)
            #print("The inertia is", self.I[0], self.I[-1], self.I.shape)
            #print("cp is", cp)
        elif self.method=="Leyrat":
            self.cond,self.rho,self.cp, self.I = effective_params_from_porosity_Leyrat(self.p,k,rho,cp)
            #print("The inertia is", self.I[0], self.I[-1], self.I.shape) 
        self.qheat = np.full(self.nx, 0)
      
    #### T dependent bi-ayer 
    def bilayer_spaces_nx(self,porosity1,porosity2,d,transition,method,bilayer,ini_Klinger_temp):
        """
        Generate an bilayered surface profile.
        PARAMS:
            interface - in meters, controls the thickness of the top layer. 
            transition - thickness of the smooth transition between the top and bottom layer.
        """
        self.key="bi"
        #layer 1 (top) and 2 (bot) parameters 
        self.p1=porosity1
        self.p2=porosity2
        self.interface=d
        self.transition=transition
        self.method=method
        self.bilayer=bilayer
        #Bulk Properties
        rho,k,cp=self.bulk_params(ini_Klinger_temp)
        
        if method=="Shoshany":
            cond_top, rho_top, cp_top, self.I1 = effective_params_from_porosity_Soshany(self.p1, k,rho,cp)
            cond_bot,rho_bot,cp_bot, self.I2 = effective_params_from_porosity_Soshany(self.p2, k,rho,cp)
        elif method=="Leyrat":
            cond_top, rho_top, cp_top, self.I1 = effective_params_from_porosity_Leyrat(self.p1, k,rho,cp)
            cond_bot,rho_bot,cp_bot, self.I2 =  effective_params_from_porosity_Leyrat(self.p2, k,rho,cp)
        print("I1",self.I1)
        print("I2",self.I2, '\n\n')
        #top and bottom layer seasonal skin depth
        self.seasonal_skin_depth_top=self.seasonal_skin(cond_top, rho_top, cp_top)
        self.seasonal_skin_depth_bot=self.seasonal_skin(cond_bot,rho_bot,cp_bot)
        
        #self.max_depth=10*(max(self.seasonal_skin_depth_top,self.seasonal_skin_depth_bot))
        self.max_depth=25000.0
        if self.interface>self.max_depth:
            print("d is greater than max depth")
            self.max_depth=self.interface+self.max_depth
        #self.max_depth=10*self.seasonal_skin_depth_top
        #self.max_depth=10*self.seasonal_skin_depth_bot
        
        """
        dr is the spacing in depth, dr1 is for layer1 and dr2 for layer2
        dr1=MIN(dr obtained with the Fourier modulus with I=I1, d_day1/10,d/10))
        dr2 in the lower layer (=MIN(dr obtained with the Fourier modulus with I=I2, d_day2/10)
                                
        """
        #Fourier modulus and diurnal skin depth top layer
        self.diurnal_skin_depth_top=self.thermal_skin(cond_top, rho_top, cp_top)
        self.fourier_modulus_spacing_top=self.depth_increment(cond_top, rho_top, cp_top)
        self.dr1=min(self.fourier_modulus_spacing_top,self.diurnal_skin_depth_top/10, self.interface/10)
        
        
        #To keep minimum 100 points in first layer
        if self.diurnal_skin_depth_top<self.interface:
            N1=11
            space1=np.linspace(0,self.diurnal_skin_depth_top**(1/4),N1)
            self.spaces1=space1**(4)
            
            
            mean2 = (self.interface-self.diurnal_skin_depth_top)/2
            #mean2 = (self.interface)/2
            thick2 = (self.interface-self.diurnal_skin_depth_top)*20
            #thick2 = (self.interface)*20
            
            
            N2=1000
            space2 = np.linspace(0, (self.interface-self.diurnal_skin_depth_top), N2)
            #space2 = np.linspace(self.diurnal_skin_depth_top, (self.interface), N2)
            #space1=space1**(1/4)
            distances2 = np.abs(space2 - mean2)
            
            k_=100*(self.interface-self.diurnal_skin_depth_top)
            #k_=1
            sigmoid2 = 1 * (1 + np.exp(-k_*(distances2 - mean2) / mean2 / thick2))
            sigmoid2 /= np.max(sigmoid2)

            self.spaces2 = np.zeros(N2)
            
            self.spaces2 = self.diurnal_skin_depth_top+((np.cumsum(sigmoid2) * (self.interface-self.diurnal_skin_depth_top)) / np.sum(sigmoid2))
            #self.spaces2 = ((np.cumsum(sigmoid2) * (self.interface-self.diurnal_skin_depth_top)) / np.sum(sigmoid2))
            #self.spaces2 = ((np.cumsum(sigmoid2) * (self.interface)) / np.sum(sigmoid2))
            
            
            self.top_spaces=np.concatenate((self.spaces1[:], self.spaces2[:]))
            print("dr1 =", "{:.6f}".format(self.spaces1[1]-self.spaces1[0]))
            print("dr2 =", "{:.6f}".format(self.spaces2[1]-self.spaces2[0]))
            print("N1 =", self.spaces1.shape[0])
            print("N2 =", self.spaces2.shape[0])
            print("Z1 =", self.spaces1[0],self.spaces1[-1])
            print("Z2 =", self.spaces2[0],self.spaces2[-1])
        elif self.diurnal_skin_depth_top>self.interface:
            print("Diurnal skin depth is greater than d =", self.interface)
            N1=10
            top_spaces_=np.linspace(0,self.interface**(1/3),N1)
            self.top_spaces=top_spaces_**3
            
            print("dr1 = dr2 =", "{:.6f}".format(self.top_spaces[1]-self.top_spaces[0]))
            print("N1 = N2 =", self.top_spaces.shape[0])
            print("Z1 = Z2 =", self.top_spaces[0],self.top_spaces[-1])
            
            
        '''    
        mean1 = self.interface/2
        thick1 = self.interface*20
        space1 = np.linspace(0, self.interface, N1-1)
        #space1=space1**(1/4)
        distances1 = np.abs(space1 - mean1)

        sigmoid1 = 1 * (1 + np.exp(-100*self.interface*(distances1 - mean1) / mean1 / thick1))
        sigmoid1 /= np.max(sigmoid1)

        self.spaces1 = np.zeros(N1)
        
        self.spaces1[1:] = np.cumsum(sigmoid1) * self.interface / np.sum(sigmoid1)
        '''
        

        N3=100
        mean3 = self.transition/2
        thick3 =self.transition*20
        space3 = np.linspace(0, (self.transition), N3)
        distances3 = np.abs(space3 - mean3)
        sigmoid3 =  1 * (1 + np.exp(-(distances3 - mean3) / mean3 / thick3))
        sigmoid3 /= np.max(sigmoid3)        
        self.spaces3 = (self.interface)+(np.cumsum(sigmoid3) *(self.transition) / np.sum(sigmoid3))
        
        
        #Fourier modulus and diurnal skin depth bottom layer
        self.diurnal_skin_depth_bot=self.thermal_skin(cond_bot,rho_bot,cp_bot)
        self.fourier_modulus_spacing_bot=self.depth_increment(cond_bot,rho_bot,cp_bot)
       
        N4=200
        self.dr4=(self.spaces3[-1]-self.spaces3[-2])
        Z4=self.spaces3[-1]+(N4*self.dr4)
        print('Z4 is', Z4)
        space4_=np.linspace(self.spaces3[-1]**(1/2),Z4**(1/2),N4)
        space4 = space4_**2
        self.spaces4=space4[1:]
        #print('the size of extra_spaces is',self.spaces4.shape[0])
        
        
        self.dr5=min(self.fourier_modulus_spacing_bot,self.diurnal_skin_depth_bot/10 )
        #Z4=2*max(self.seasonal_skin_depth_top,self.seasonal_skin_depth_bot)
        Z5=Z4+((self.max_depth-Z4)/5)
        print('Z5 is', Z5)
        
        #N5=int((Z5-Z4)/(self.dr5))
        N5=int((Z5-Z4)/(10*self.dr5))
        space5=np.linspace(Z4,Z5,N5)
        self.spaces5 = space5[1:]
        
        extra_spaces_=np.linspace(self.spaces4[-1]**(1/2),self.spaces5[0]**(1/2),200)
        extra_spaces = extra_spaces_**2
        extra_spaces=extra_spaces[1:-1]
        #print("the extra spcae",extra_spaces[0],extra_spaces[-1])
        #print('the size of extra_spaces is',extra_spaces.shape[0])
        
        
        
        # self.dr6=10*self.dr5
        # N6=int((self.max_depth-Z5)/self.dr6)
        N6=1000
        space_6=np.linspace(Z5**(1/2),(self.max_depth-5000.)**(1/2),N6)
        space6=space_6**2
        self.spaces6 = space6[1:]
        
        
        space7=np.linspace(space6[-1], self.max_depth,50)
        self.spaces7 = space7[1:]
        
        #Whole depth vector
        self.spaces = np.concatenate((self.top_spaces,self.spaces3,self.spaces4,extra_spaces,self.spaces5,self.spaces6,self.spaces7))
        
        
        
        
        print("dr3 =", "{:.6f}".format(self.spaces3[1]-self.spaces3[0]))
        print("dr4 =", "{:.6f}".format(self.dr4))
        print("dr5 =", "{:.6f}".format(10*self.dr5))
        print("dr6_1 =", "{:.6f}".format(self.spaces6[1]-self.spaces6[0]))
        print("dr6_2 =", "{:.6f}".format(self.spaces6[-1]-self.spaces6[-2]))
        
        
        print("N3 =", self.spaces3.shape[0])
        print("N4 =", self.spaces4.shape[0])
        print("N5 =", self.spaces5.shape[0])
        print("N6 =", self.spaces6.shape[0])
        print("N7 =", self.spaces7.shape[0])
        
        
        print("Z3 =", self.spaces3[0],self.spaces3[-1])
        print("Z4 =", self.spaces4[0],self.spaces4[-1])
        print("Z5 =", self.spaces5[0],self.spaces5[-1])
        print("Z6 =", self.spaces6[0],self.spaces6[-1])
        print("Z7 =", self.spaces7[0],self.spaces7[-1])
        
        
        print("N =",self.spaces.shape[0] )
        print("Z =", "{:.4f}".format(self.max_depth))
        print("Top layer diurnal skin depth =", "{:.6f}".format(self.diurnal_skin_depth_top))
        print("Bottom layer diurnal skin depth =", "{:.6f}".format(self.diurnal_skin_depth_bot))
        print("Top layer seasonal skin depth =", "{:.6f}".format(self.seasonal_skin_depth_top))
        print("Bottom layer seasonal skin depth =", "{:.6f}".format(self.seasonal_skin_depth_bot))
        print("Bottom layer fourier modulus spacing =", "{:.6f}".format(self.fourier_modulus_spacing_bot))
        print("Top layer  fourier modulus spacing =", "{:.6f}".format(self.fourier_modulus_spacing_top),'\n\n\n')
        #dr=min(self.depth_increment(self.Cond, self.Rho, self.Cp),self.thermal_skin(self.Cond, self.Rho, self.Cp)/20, self.d/10 )
        
        #self.nx = int((10*)/dr) + 1 
        self.nx=self.spaces.shape[0]
        
         # transition in (m)
        if bilayer=="Sigmoid":
            self.cond = bilayer_sigmoid(self.spaces, cond_top, cond_bot, self.interface, self.transition)
            self.rho = bilayer_sigmoid(self.spaces, rho_top, rho_bot, self.interface, self.transition)
            self.cp = bilayer_sigmoid(self.spaces, cp_top, cp_bot, self.interface, self.transition)
            self.I = bilayer_sigmoid(self.spaces, self.I1, self.I2, self.interface, self.transition)
            
        elif bilayer=="Linear":
            self.cond = bilayer_linear(self.spaces, cond_top, cond_bot, self.interface, self.transition)
            self.rho = bilayer_linear(self.spaces, rho_top, rho_bot, self.interface, self.transition)
            self.cp = bilayer_linear(self.spaces, cp_top, cp_bot, self.interface, self.transition)
            self.I = bilayer_linear(self.spaces, self.I1, self.I2, self.interface, self.transition)
            
        self.p = bilayer_sigmoid(self.spaces, self.p1, self.p2, self.interface, self.transition)
        self.qheat = np.full(self.nx, 0)
    def bilayer_prof(self,T):
        rho,k,cp=self.bulk_params(T)
        
        if self.method=="Shoshany":
            self.cond,self.rho,self.cp, self.I = effective_params_from_porosity_Soshany(self.p,k,rho,cp)
            #print("The inertia is", self.I[0], self.I[-1], self.I.shape)
            #print("cp is", cp)
        elif self.method=="Leyrat":
            self.cond,self.rho,self.cp, self.I = effective_params_from_porosity_Leyrat(self.p,k,rho,cp)
            #print("The inertia is", self.I[0], self.I[-1], self.I.shape) 
        self.qheat = np.full(self.nx, 0)
      
    def multilayer_prof(self,method):
        self.key="multi"
        self.method=method
        phi_0=0.8# Porosity at the surface

        g=self.gravity

        # Water ice Compaction constant (SI)
        lambda_ice = 4.91*1e-6
        #Depth (m)
        # 2-3 cases, 
        self.spaces = np.linspace(0,2000,3000)
        H =  1/(g*lambda_ice*self.rho_b) #Scale factor

        #Depth (m)
        max_depth=400
        N_ini=10*max_depth
        self.spaces = np.linspace(0,max_depth,N_ini)
        dr_initial=self.spaces[1]-self.spaces[0]
        #Effective params
        self.I,self.p,self.rho,self.cond = params_multilayer(self.spaces,phi_0,H,self.rho_b,self.k_b,self.cp,self.method)
        
        self.diurnal_depth0=self.thermal_skin(self.cond[0], self.rho[0], self.cp)
        #print(np.where(self.diurnal_depth0[0]/10>self.diurnal_depth0))
        #self.diurnal_depth0=min(self.diurnal_depth0)
        self.seasonal_depth0=self.seasonal_skin_depth(self.cond[0], self.rho[0], self.cp)
        print("diurnal_depth0",self.diurnal_depth0)
        print("seasonal_depth0",self.seasonal_depth0)
        
        self.diurnal_depth1=self.thermal_skin(self.cond[-1], self.rho[-1], self.cp)
        self.seasonal_depth1=self.seasonal_skin_depth(self.cond[-1], self.rho[-1], self.cp)
        print("diurnal_depth1",self.diurnal_depth1)
        print("seasonal_depth1",self.seasonal_depth1)
        
        if dr_initial>self.diurnal_depth0/10:
            print("No initially dr was not good")
            N1=int((self.seasonal_depth1)/(self.diurnal_depth0/10))
            print("new depth1 size", N1)
            self.spaces1=np.linspace(0,self.seasonal_depth1,N1)
            
            N2=int((max_depth-(self.seasonal_depth1))/dr_initial)
            print("new depth2 size", N2)
            self.spaces2=np.linspace(self.seasonal_depth1,max_depth,N2)
            
            self.spaces=np.concatenate((self.spaces1,self.spaces2[1:]))
            print("total depth size is", self.spaces.shape)
            self.I,self.p,self.rho,self.cond = params_multilayer(self.spaces,phi_0,H,self.rho_b,self.k_b,self.cp,method)
            
        self.nx=self.spaces.shape[0]
        self.qheat = np.full(self.nx, 0)
        self.cp=np.full(self.nx, self.cp)
        
    
    def thermal_skin(self, cond, rho, cp):            
        omega = (2*np.pi) / self.day_period
        alpha = (cond/(rho*cp))
        self.skin = np.sqrt(2 * alpha / omega)
        return self.skin
        
    def seasonal_skin(self, cond, rho, cp):
        alpha=(cond/(rho*cp))     
        omega= (2*np.pi)/self.season_period
        self.ls_season=np.sqrt(2*alpha/omega) #thermal skin depth ls
        return self.ls_season
        
    def depth_increment(self, cond, rho, cp):
        diffu_alpha=(cond/(rho*cp))
        self.dx=np.sqrt((diffu_alpha*1.0*self.ts))        
        return self.dx






def bilayer_old(x, start, end, inter, transition=1): 
    """
    Returns a bilayer profile (array) with a smooth
    transition (tanh) between a 'start' and 'end' values
    located depth 'inter' and of thickness 'transition'.
    PARAMS:
        x - array representing the space discretisation.
        transition - in meters, thickness of the transition bw top and bot.
    """
    xprime = (x - inter) / x.max() * 1 / transition
    res = (start + end) / 2 + (end - start) / 2 * np.tanh(xprime)
    
    return res

def bilayer_tanh(x, property1, property2, interface, transition):
    properties = np.zeros_like(x)
    properties[x <= interface] = property1
    properties[(x > interface) & (x <= interface + transition)] = tanh(
        x[(x > interface) & (x <= interface + transition)], interface, transition, property1, property2)
    properties[x > interface + transition] = property2
    return properties


def bilayer_sigmoid(x, property1, property2, interface, transition):
    properties = np.zeros_like(x)
    properties[x < interface] = property1
    sigmoid_samp = sigmoid(
        x[(x >= interface) & (x <= interface + transition)], interface, transition, property1, property2)
    #print("sigmoid_samp",sigmoid_samp)
    if property2!=property1:
        sigmoid_samp=(sigmoid_samp-np.min(sigmoid_samp))/(np.max(sigmoid_samp)-np.min(sigmoid_samp))
        sigmoid_samp=np.min([property1, property2])+sigmoid_samp*(np.max([property1,property2])-np.min([property1, property2]))
        properties[(x >= interface) & (x <= (interface + transition))]=sigmoid_samp
    else:
        properties[(x >= interface) & (x <= (interface + transition))] = sigmoid(
            x[(x >= interface) & (x <= interface + transition)], interface, transition, property1, property2)
    properties[x > (interface + transition)] = property2
    return properties

def bilayer_linear(x, property1, property2, interface, transition):
    properties = np.zeros_like(x)
    properties[x <= interface] = property1
    properties[(x > interface) & (x <= (interface + transition))] = linear(
        x[(x > interface) & (x <= (interface + transition))],interface, transition, property1, property2)
    properties[x > (interface + transition)] = property2
    return properties

def sigmoid(x, interface, transition, property1, property2, k=10):
    return  property1+((property2-property1 ) / (1 + np.exp(-k * (x - (interface+transition/2))/ transition )))


def tanh(x, interface, transition, property1, property2):
    xprime = (x - (interface+transition/2)) / x.max() * 1 / transition
    res = (property1 + property2) / 2 + (property2 - property1) / 2 * np.tanh(xprime)
    return res

def linear(x,interface, transition, property1, property2):
    return ((property2-property1)/transition)*x+(property1-((property2-property1)/transition)*interface)






#to calculate effective parameters based on porosity and bulk K, rho, cp values
def effective_params_from_porosity_Soshany(p,k,rho,cp,pc=0.7,n=3):
    p0=1-(1-p)**(1/n)
    I=((1 - p) * ((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n * k * rho * cp)**0.5
    #print("Inertia is",I)
    corr_factor=((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n 
    #print("the correction factor to conductivity is:", corr_factor)
    return corr_factor*k,rho*(1-p),cp*(1-p)/(1-p), I
   
#to calculate effective parameters based on porosity and bulk K, rho, cp values 
def effective_params_from_porosity_Leyrat(p,k,rho,cp):
    I=np.sqrt((1-p)*k*rho*cp)
    print("Inertia is",I)
    return k*(1-p),rho*(1-0),cp*(1-p)/(1-p), I

def params_multilayer(spaces,phi_0,H,rho_b,k_b,cp,method):
    #Effective density as a function of depth
    rho = rho_b/(1+phi_0*np.exp(-spaces/H)/(1-phi_0))
    
    
    p=1-(rho/rho_b) #porosity
    if method=="Shoshany":
        n=2
        pc=0.7
        p0=1-(1-p)**(1/n)
        I=((1 - p) * ((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n * k_b * rho_b * cp)**0.5
        
        corr_factor=((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n
               
        cond=k_b*corr_factor         
        
    elif method=="Leyrat":
        I=((1-p)*k_b * rho_b * cp)**0.5
        cond=k_b*(1-p)
      
    return I,p,rho,cond
    
    

            