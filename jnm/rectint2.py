#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  3 11:20:18 2017

@author: ogurcan
"""

import numpy as np
import scipy.integrate as spi
import matplotlib.pylab as plt

def rect_int(f,rect):
    x0=rect[0,0]
    y0=rect[0,1]
    x1=rect[0,0]+rect[1,0]
    y1=rect[0,1]+rect[1,1]

    ai=spi.fixed_quad(lambda x: np.imag(f(x+1j*y0)),x0,x1,n=7)
    bi=spi.fixed_quad(lambda y: np.imag(1j*f(x1+1j*y)),y0,y1,n=7)
    ci=spi.fixed_quad(lambda x: np.imag(f(x+1j*y1)),x1,x0,n=7)
    di=spi.fixed_quad(lambda y: np.imag(1j*f(x0+1j*y)),y1,y0,n=7)
#    return (ai[0],bi[0],ci[0],di[0])
    return (1j*(ai[0]+bi[0]+ci[0]+di[0]))

def plot_rects(rects):
    for r in rects:
        plt.plot((r[0,0],r[0,0]+r[1,0],r[0,0]+r[1,0],r[0,0],r[0,0]),(r[0,1],r[0,1],r[0,1]+r[1,1],r[0,1]+r[1,1],r[0,1]))


def checkrect(dfpf,rect):
    roots=[]
    res=rect_int(dfpf,rect)
    numroots2=np.real(res/np.pi/1j)
    rsz=0.1
#    print(rect)
    if(numroots>2.01 or numroots2<-0.1 or (np.rint(numroots2)==2 and (rect[1,0]>rsz or rect[1,1]>rsz))):
        r1=np.array([[rect[0,0],rect[0,1]],[rect[1,0]/2,rect[1,1]/2]])
        r2=np.array([[rect[0,0]+rect[1,0]/2,rect[0,1]],[rect[1,0]/2,rect[1,1]/2]])
        r3=np.array([[rect[0,0],rect[0,1]+rect[1,1]/2],[rect[1,0]/2,rect[1,1]/2]])
        r4=np.array([[rect[0,0]+rect[1,0]/2,rect[0,1]+rect[1,1]/2],[rect[1,0]/2,rect[1,1]/2]])
        roots=roots+checkrect(dfpf,r1)
        roots=roots+checkrect(dfpf,r2)
        roots=roots+checkrect(dfpf,r3)
        roots=roots+checkrect(dfpf,r4)
#        print("rect=",rect)
#        print("numroots2=",numroots2)
#    elif(numroots2<0.01):
#        print("no root here!")
    elif(np.rint(numroots2)==2 and rect[1,0]<rsz and rect[1,1]<rsz):
#        print("root found")
        roots=[rect]
    elif(np.rint(numroots2)==1 and rect[1,0]<rsz and rect[1,1]<rsz):
#        print("root found")
        roots=[rect]
    elif(np.rint(numroots2)==-2 and rect[1,0]<rsz and rect[1,1]<rsz):
#        print("root found")
        roots=[]
    elif(np.rint(numroots2)==0):
#        print("no root here!")
        roots=[]
    else:
        print("strange result in checkrect!")
        print("numroots2=",numroots2)
        print("rect=",rect)
        plot_rects([rect])
    return roots
