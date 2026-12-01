#%%
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 16:00:59 2026

@author: elouen
"""
import numpy as np
import matplotlib.pylab as plt
from egy_linsolver import Eigen_solver

# Initiating solver instance
egy = Eigen_solver()

# Physical parameters
dict_param = {"Ln" : 1.0, # radial ions density gradient caracteristic lenght -(1/n dn/dr)^-1
              "LT" : 0.4, # radial ions temperature gradient caracteristic lenght -(1/T dT/dr)^-1
              "LB" : 5.0, # radial magnetic field gradient caracteristic lenght (generally close to the major radius of the tokamak)
              "kpar" : 0.01, # parallel wavelenght
              "tau" : 1.0} # electrons/ions temperature ratio
egy.parameters(dict_param, instability="ITG")


# k-space 1D grid
Ny, Ly = 128, 32*np.pi
dky = 2*np.pi/Ly 
kx = np.array([0])
ky = np.arange(0, Ny)*dky
egy.k_grid_iregular(kx, ky)

# numerical method
egy.num_method(method = "follow_roots", ky0 = 0.8)

# resolution
nsols = 4
om_sol, kx_mesh, ky_mesh = egy.run(progress_bar=True, nsols=nsols)


# Plot the kx=0 axis, for each mode
fig, ax = plt.subplots(nrows = 1, ncols = 1, figsize = (8,7))

clist1=['k','b','r','g']
clist2=['k--','b--','r--','g--']
for l in range(nsols):
    ax.plot(ky_mesh[0,:],np.imag(om_sol[0,:,l]), clist1[l]) # les solution sont adimensionelomky[:,l]*kys
    ax.plot(ky_mesh[0,:],np.real(om_sol[0,:,l]), clist2[l])
    
# mise en forme
ax.set_xlabel(r"$k_y$", fontsize=18)
ax.set_ylabel(r"$\gamma, \omega$", fontsize=18)
ax.tick_params(labelsize = 16)

fig.tight_layout()
plt.show()
