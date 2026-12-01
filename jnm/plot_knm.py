#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 28 21:29:06 2017

@author: ogurcan
"""

import numpy as np
import rectint as ri
import matplotlib.pylab as plt
import scipy.optimize as sop
from knmzpd import knmzpd,dknmzpd

etai=2.5
LnbyR=0.2
rbyR=0.18
kpar=0.01
kx=0.0
ky=1.3
tau=1.0
d0=0.0
d1=0.2
d2=0.0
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
#plt.subplot(211)
knmzpd=np.vectorize(knmzpd,excluded=['zb','zc','zd','b','n','m'])
dknmzpd=np.vectorize(dknmzpd,excluded=['zb','zc','zd','b','n','m'])
#plt.pcolormesh(omx,omy,np.real(knmzpd(om,za,zb,zc,zd,b,1,0)),rasterized=True,cmap='seismic',vmax=0.5,vmin=-0.5)
#CS=plt.contour(omx,omy,np.real(knmzpd(om,za,zb,zc,zd,b,1,0)),np.arange(-0.5,0.5,0.01),colors='k')
#plt.clabel(CS, fontsize=9, inline=1)
#plt.colorbar()
#plt.subplot(222)
#plt.pcolormesh(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,3,0)),rasterized=True,cmap='seismic',vmax=0.1,vmin=-0.1)
#CS=plt.contour(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,3,0)),np.arange(-0.1,0.1,0.01),colors='k')
#plt.clabel(CS, fontsize=9, inline=1)
#plt.colorbar()
#plt.subplot(223)
#plt.pcolormesh(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,1,2)),rasterized=True,cmap='seismic',vmax=0.1,vmin=-0.1)
#CS=plt.contour(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,1,2)),np.arange(-0.1,0.1,0.01),colors='k')
#plt.clabel(CS, fontsize=9, inline=1)
#plt.colorbar()
#plt.subplot(224)
#plt.pcolormesh(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,1,1)),rasterized=True,cmap='seismic',vmax=0.1,vmin=-0.1)
#CS=plt.contour(omx,omy,np.real(jnm.Knm(za,zb,zc,zd,b,1,1)),np.arange(-0.1,0.1,0.01),colors='k')
#plt.clabel(CS, fontsize=9, inline=1)
#plt.colorbar()
#plt.subplot(212)
omi=np.linspace(-1,1,500)
om=1j*omi-0.7
za=-(om+1j*d0*b)/payda
k10=knmzpd(om,za,zb,zc,zd,b,1,0)
dk10=dknmzpd(za,zb,zc,zd,b,1,0)
plt.plot(omi,np.real(k10),omi,np.real(dk10),omi,np.real(k10+dk10))