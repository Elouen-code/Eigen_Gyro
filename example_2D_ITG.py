#%%
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 16:00:59 2026

@author: elouen
"""
import numpy as np
import matplotlib.pylab as plt
from matplotlib.colors import TwoSlopeNorm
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


# k-space regular grid
Nx, Ny = 32, 32
Lx, Ly = 16*np.pi, 16*np.pi
egy.k_grid_regular(Nx, Ny, Lx, Ly)

# numerical method
egy.num_method(method = "follow_roots", ky0 = 0.8)

# resolution
om_sol, kx_mesh, ky_mesh = egy.run(progress_bar = True, nsols=2)



# Colormesh for unstable and less damped mode
fig, ax = plt.subplots(nrows = 1, ncols = 2, figsize = (17,8))
om_plot = np.imag(om_sol) # choice between frequency and growth rate

# colormesh 1
z_lim = max(np.abs(np.nanmin(om_plot[:,:,0])), np.abs(np.nanmax( om_plot[:,:,0])))
norm = TwoSlopeNorm(vmin = -z_lim, vcenter = 0, vmax = z_lim)
pcm = ax[0].pcolormesh(kx_mesh, ky_mesh, om_plot[:,:,0], cmap="bwr", norm=norm)

cbar = fig.colorbar(pcm, ax=ax[0], fraction=0.046, pad=0.04)
cbar.set_label(r"$\gamma$", fontsize=22, rotation=0, labelpad=15)
cbar.ax.tick_params(labelsize = 16)

ax[0].set_title("Unstable eigenmode", fontsize = 20)
ax[0].set_xlabel(r"$k_x$", fontsize=18)
ax[0].set_ylabel(r"$k_y$", fontsize=18)
ax[0].tick_params(labelsize = 16)
ax[0].set_aspect("equal")

# colormesh 1
z_lim = max(np.abs(np.nanmin(om_plot[:,:,1])), np.abs(np.nanmax( om_plot[:,:,1])))
norm = TwoSlopeNorm(vmin = -z_lim, vcenter = 0, vmax = z_lim)
pcm = ax[1].pcolormesh(kx_mesh, ky_mesh, om_plot[:,:,1], cmap="bwr", norm=norm)

cbar = fig.colorbar(pcm, ax=ax[1], fraction=0.046, pad=0.04)
cbar.set_label(r"$\gamma$", fontsize=22, rotation=0, labelpad=15)
cbar.ax.tick_params(labelsize = 16)

ax[1].set_title("Less damped eigenmode", fontsize = 20)
ax[1].set_xlabel(r"$k_x$", fontsize=18)
ax[1].set_ylabel(r"$k_y$", fontsize=18)
ax[1].tick_params(labelsize = 16)
ax[1].set_aspect("equal")

fig.tight_layout()
plt.show()
