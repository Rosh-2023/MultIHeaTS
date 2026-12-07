#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 12 11:01:11 2024

@author: raza
"""
import numpy as np
from matplotlib import pyplot as plt

def bulk_params(T):
    rho_bulk=918
    k_bulk=5.67/T*100.0 #W/m/K
    CP = (7.49*0.001*T+0.09)*1000.0 #bulk heat capacity (Jkg-1K-1) Klinger 1981 (eq. 4)
    return rho_bulk, k_bulk,CP    
   
def effective_params_from_porosity_Soshany(p,k,rho,cp,pc=0.7,n=2):
    p0=1-(1-p)**(1/n)
    I=((1 - p) * ((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n * k * rho * cp)**0.5
    #print("Inertia is",I)
    #corr_factor=((1 - p0 / pc) ** (4.1 * p0 + 0.22)) ** n 
    return I

k,rho,cp=bulk_params(100) 
p=np.linspace(0,0.99,10000)
I1=effective_params_from_porosity_Soshany(p,k,rho,cp,pc=0.7,n=1)
I2=effective_params_from_porosity_Soshany(p,k,rho,cp,pc=0.7,n=2)
I3=effective_params_from_porosity_Soshany(p,k,rho,cp,pc=0.7,n=3)

fig, ax = plt.subplots()
ax.plot(p,I1,'r',label='n=1')
ax.plot(p,I2,'k',label='n=2')
ax.plot(p,I3,'g',label='n=3')
fig.suptitle('Shoshany method for different n, T_Klinger = 100K ')

ax.set_xlabel('Porosity')
ax.set_ylabel('Inertia (MKS)')
ax.legend()

plt.show()