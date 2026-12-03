#%%
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 16:00:59 2026

@author: elouen
"""
import numpy as np
from egy_linsolver import Eigen_solver

# __________________________________Initiating solver instance______________________________________
egy = Eigen_solver()



# ______________Physical parameters definition (for ITG implemented dielectric function)____________
# In the implemented ITG case the solver need 4 dimensionless parameters for the resolution: tau | eta=Ln/LT | kpar*Ln | Ln/LB
# The user can give only the dimensioless parameters or a closed set of parameters that could lead to the computation of all necessary dimensionless paramters
# If both dimensionless and independant parameters are define in the dictionary, the code give priority to the dimensioless parameter
# (for exemple if tau, Ti and Te are given, the code will use the value of tau for the resolution)

dict_param = {"Ln" : 1.0, # radial ions density gradient caracteristic lenght -(1/n dn/dr)^-1
              "LT" : 0.4, # radial ions temperature gradient caracteristic lenght -(1/T dT/dr)^-1
              "LB" : 5.0, # radial magnetic field gradient caracteristic lenght (generally close to the major radius of the tokamak)
              "kpar" : 0.01, # parallel wavelenght
              "tau" : 1.0} # electrons/ions temperature ratio

# Set the physical parameters (instability="ITG" chose the implemented ITG dispersion relation for the resolution)
egy.parameters(dict_param, instability="ITG")

# The value of dimensionless parameters used to solve the dispersion relation could be call back with:
parameters = egy.get_param()



# _____________________________________k-space grid resolution______________________________________
# A regular 2D-grid (coresponding to a DNS simulated grid) could be define from caracteristic parameters Nx, Ny, Lx, Ly
# The solver used lenght dimensiolized by thermal Larmor radius for the implemented ITG case.
Nx, Ny = 64, 64
Lx, Ly = 16*np.pi, 16*np.pi
egy.k_grid_regular(Nx, Ny, Lx, Ly)

# An iregular/arbitrary grid could be set by defineing each axis with the 1D array (kx and ky).
# Some iregular grid (or regular coarse grid) are not compatible with the "folow_roots" method and cold need to some wrong numerical result
kx, ky = np.linspace(0, 10, 10), np.linspace(0, 10, 10)
egy.k_grid_iregular(kx, ky)



# _____________________________________Numerical method parameters______________________________________
# Numerical parameters and the numerical methodology ('follow_roots' or 'full_braketing') could be specified if necessary.
# 'full_braketing' = Use the braketing algorithm to solve the roots for every wave number on over the gris 
# 'follow_roots' = Use the braketing algorithm for an inital wave number on the y axis (at ky0), and use the precedent solution in k-space to compute a new one
# The folowing line show the default value for this parameters, and the function to change them:
egy.num_method(method = "follow_roots", eps_error = 0.01, bracket_rectsize = 0.1, ky0 = 0.8, traking_rect = 0.3)



# ______________________________________Tunned dielectric function______________________________________
# A user define dispersion relation could be solve by deting the dielectric function eps(om, kx, ky, param) and it's derivative over complex frequency d_eps(om, kx, ky, param)
# om = complexe frequency | kx, ky = 2D-wavenumber coordinate | param = dictionary with all the physical (dimensionless) parameters needed for the calculation
# The tunned dispersion relation reltion could be set in the solver using:
eps = lambda om, kx, ky, param : om**2
d_eps = lambda om, kx, ky, param : 2*om
egy.dielectric_function(eps, d_eps)

# eps and d_eps don't need to be numpy vectorized, the solver to it's own vectorization
# The parameters given to the solver musst corespond to the one expected in param. To specify the tunned model a non-implemented name musst be given as instability.
egy.parameters(dict_param, instability="my_instability")



# ______________________________________Run the roots resolution________________________________________
# Compute over the grid the nsols roots of the dispersion relation. om_sol.shape = (Nx, Ny, nsols)
# For the implemented ITG case, lenght space is dimensilized by ion thermal Larmor radius and time is dimensiolized by ion thermal caracteristic time Ln/vt (with vt**2 = Ti/mi)
# If the grid was build using egy.k_grid_regular(), only the upper plane (ky>0) will be retrun by assuming Hermitian symetry. 
# **kwarg could be added related to the scipy.least_squares function used to find the roots after the braketing
om_sol, kx_mesh, ky_mesh = egy.run(progress_bar = True, nsols=1)

# An implemented routines for solution saving is avaible. Based on .json file, and need the relatif file_path. The function save the last egy.run() result
file_output = "my_save.json"
egy.save(file_output)