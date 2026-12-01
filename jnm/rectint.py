#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  3 11:20:18 2017

@author: ogurcan
"""

import numpy as np
import scipy.integrate as spi
import matplotlib.pylab as plt

# calcul l'integral de contour pour un rect donnée et une fonction f
def rect_int(f,rect):
    # rect correspon à un carré dans le plan complexe / rect = [[omega_0,gamma_0],[omega_1,gamma_1]]
    x0=rect[0,0]
    y0=rect[0,1]
    x1=rect[0,0]+rect[1,0]
    y1=rect[0,1]+rect[1,1]
    nx=np.minimum(np.maximum(11,np.int_((x1-x0)*21)),77)
    ny=np.minimum(np.maximum(11,np.int_((y1-y0)*21)),77)
    ai=spi.fixed_quad(lambda x: np.imag(f(x+1j*y0)),x0,x1,n=nx)
    bi=spi.fixed_quad(lambda y: np.imag(1j*f(x1+1j*y)),y0,y1,n=ny)
    ci=spi.fixed_quad(lambda x: np.imag(f(x+1j*y1)),x1,x0,n=nx)
    di=spi.fixed_quad(lambda y: np.imag(1j*f(x0+1j*y)),y1,y0,n=ny)
#    return (ai[0],bi[0],ci[0],di[0])
    return (1j*(ai[0]+bi[0]+ci[0]+di[0]))

# affiche dans le plan complexe (omega, gamma) les rectangles considéré pour le calcul
def plot_rects(rects):
    for r in rects:
        plt.plot((r[0,0],r[0,0]+r[1,0],r[0,0]+r[1,0],r[0,0],r[0,0]),(r[0,1],r[0,1],r[0,1]+r[1,1],r[0,1]+r[1,1],r[0,1]))
    plt.axis('equal')
    plt.grid()


# cherche le/les carré le/les plus petit (de taille rsz x rsz) ou se trouve la/les solutions / revoie tout les carrées (dans le plan comlexe) les plus petit contenant des solution
def checkrect(dfpf,rect,rsz=1):
    roots=[] # roots contient tout les carrés contenant chancun une racine
    res=rect_int(dfpf,rect) # calcul l'integral sur le contour
    numroots=np.real(res/2/np.pi/1j) # corespond au nombre de (zeros-poles) dans le carré / on précise la partie réel pour avoir un nombre réel mais la partie imaginaire est nul
    #print(rect) 
    
    # si il y a plusieur racine (ou au moins un pôle qui cacherais une racine) dans le carré ou si il n'y a qu'un seul racine et que le carré est encore trop grand par rapport à la taille minimal désiré (rsz)
    if(numroots>1.01 or numroots<-0.1 or (np.rint(numroots)==1 and (rect[1,0]>=rsz or rect[1,1]>=rsz))):
        # r1, r2, r3, r4 corespondent a la décomposition de rect en quatre carré de même taille plus petit dans lequelle on va cherche la solution
        r1=np.array([[rect[0,0],rect[0,1]],[rect[1,0]/2,rect[1,1]/2]])
        r2=np.array([[rect[0,0]+rect[1,0]/2,rect[0,1]],[rect[1,0]/2,rect[1,1]/2]])
        r3=np.array([[rect[0,0],rect[0,1]+rect[1,1]/2],[rect[1,0]/2,rect[1,1]/2]])
        r4=np.array([[rect[0,0]+rect[1,0]/2,rect[0,1]+rect[1,1]/2],[rect[1,0]/2,rect[1,1]/2]])
        # de manière récursive on cherche dans chaque carré les racines est on ajoute les carré dans la liste des carrés solution
        roots=roots+checkrect(dfpf,r1,rsz)
        roots=roots+checkrect(dfpf,r2,rsz)
        roots=roots+checkrect(dfpf,r3,rsz)
        roots=roots+checkrect(dfpf,r4,rsz)
        #print("rect=",rect)
        #print("numroots=",numroots)
    # si une seul racine et le carré rect et de taille minimal on retourne les coordonée de ce carré
    elif(np.rint(numroots)==1 and rect[1,0]<rsz and rect[1,1]<rsz):
        #print("root found")
        roots=[rect]
    # si pas de racine mais uniquement un pole et le carré rect et de taille minimal
    elif(np.rint(numroots)==-1 and rect[1,0]<rsz and rect[1,1]<rsz):
        #print("singularity found")
        roots=[]
    # si pas de racine et le carré rect et de taille minimal
    elif(np.rint(numroots)==0):
        #print("no root here!")
        roots=[]
    else:
        print("strange result in checkrect!")
        print("numroots=",numroots)
        print("rect=",rect)
        plot_rects([rect])
        raise Exception(f"Strange result in checkrect! / numroots = {numroots} / rect = ", rect)
    
    # retourne tout les carrées (les plus rafiné) contenant chacun une racine de F
    return roots
