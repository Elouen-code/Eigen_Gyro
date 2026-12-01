#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct  4 22:01:03 2017

@author: ogurcan
"""

#import knmzpd as knm
import jnm as jnm
import numpy as np
import matplotlib.pylab as plt

omx,omy=np.meshgrid(np.linspace(-4,4,200),np.linspace(-4,4,200));
za=omx+1j*omy

zb=1.0
b=1.0

#k10=jnm.knmvec(za,zb,zc,zd,b,1,0).reshape(omx.shape).T

#k10=jnm.Knm(za,zb,zc,zd,b,1,0)
#k11=jnm.Knm(za,zb,zc,zd,b,1,1)
#k12=jnm.Knm(za,zb,zc,zd,b,1,2)
#k20=jnm.Knm(za,zb,zc,zd,b,2,0)
#k21=jnm.Knm(za,zb,zc,zd,b,2,1)
i10=jnm.Inm(za,zb,b,1,0)
plt.rc('text', usetex=True)
plt.rc('font', family='serif', size=18)
plt.pcolormesh(omx,omy,np.real(i10),cmap='seismic',vmin=-1,vmax=1,rasterized=True)
plt.colorbar()
plt.xlabel(r'$Re[\zeta_\alpha]$')
plt.ylabel(r'$Im[\zeta_\alpha]$')
plt.title(r'$I_{10}(\zeta_\alpha)$')
plt.tight_layout()
#CS=plt.contour(omx,omy,np.real(knm),(0.0, 0.00001),colors='k')
#plt.clabel(CS, fontsize=9, inline=1)
