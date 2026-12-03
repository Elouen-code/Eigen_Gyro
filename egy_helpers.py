#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 16:00:59 2026

@author: elouen
"""

# Ozgur fortran routines pour calculer les fonction Inm et Jnm (gp.inmzpd et gp.jnmzpd)
try:
    import jnm.inmzpd as gp
except ImportError:
    import Eigen_Gyro.jnm.inmzpd as gp

# usefull library
import numpy as np

#________________________________________________________________________Definition de la fonction dielectrique et ces dérivées pour ITG slab__________________________________________________________
# formule analytique de la fonction diélectrique adimensionel (epsilon pour ITG) / om est un nombre complexe
def epsitg(om, kx, ky, param):
    omdi=-2*param["Ln/LB"] # omega_DI
    za=-om/omdi # zeta alpha
    zb=-np.sqrt(2)*param["kpar*Ln"]/(np.abs(ky)*omdi) # zeta beta
    b=ky**2+kx**2
    # calcul des integrales
    i10=gp.inmzpd(za,zb,b,1,0)
    i12=gp.inmzpd(za,zb,b,1,2)
    i30=gp.inmzpd(za,zb,b,3,0)
    # calul de la fonction dielectrique
    res=1+1/param["tau"]+(i10*(om+(1-1.5*param["eta"]))+param["eta"]*(i12+i30))/omdi
    return res


# formule analytique de la dérivé de la fonction diélectrique adimensionel (dv_epsilon pour ITG) / om est un nombre complexe
def d_epsitg(om, kx, ky, param):
    omdi=-2*param["Ln/LB"] # omega_DI
    za=-om/omdi # zeta alpha
    zb=-np.sqrt(2)*param["kpar*Ln"]/(np.abs(ky)*omdi) # zeta beta
    b=ky**2+kx**2
    # calcul des integrales
    j10=gp.jnmzpd(za,zb,b,1,0)
    j12=gp.jnmzpd(za,zb,b,1,2)
    j30=gp.jnmzpd(za,zb,b,3,0)
    i10=gp.inmzpd(za,zb,b,1,0)
    # calul de la dérivé de fonction dielectrique
    res=i10/omdi+(j10*(om+(1-1.5*param["eta"]))+param["eta"]*(j12+j30))/omdi**2
    return res