#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 28 21:29:06 2017

@author: ogurcan
"""

import jnm as jnm
import numpy as np
import rectint as ri
import matplotlib.pylab as plt
import scipy.optimize as sop

etai=2.5
LnbyR=0.2
rbyR=0.18
kpar=0.01
kx=0.0
ky=1.3
tau=1.0
d0=0.0
d1=0.5
d2=0.1
d3=0.0
d4=0.0
omsi=-ky
omdi=-2*LnbyR
b=ky**2+kx**2
payda=(omdi-1j*d2*b)
omx,omy=np.meshgrid(np.linspace(-1,1,100),np.linspace(-1,1,100))
om=omx+1j*omy
za=-(om+1j*d0*b)/payda
zb=(np.sqrt(2)*kpar/omsi-1j*d1*b)/payda # negative of the zb of Inm
zc=-1j*d3*b/payda
zd=(0.5*omdi-1j*d4*b)/payda # zd=1/2 in order to recover Inm
fn=lambda x: jnm.Knm(x,zb,zc,zd,b,1,0)
k10=fn(za)
# fn=lambda x: jnm.Knm(x,zb,zc,zd,b,1,1)
# k11=fn(za)
#plt.pcolormesh(omx,omy,np.real(k10),rasterized=True,cmap='seismic',vmax=10,vmin=-10)
#plt.colorbar()
plt.pcolormesh(omx,omy,np.real(k11),rasterized=True,cmap='seismic',vmax=1,vmin=-1)
plt.colorbar()
