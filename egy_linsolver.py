#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 16:00:59 2026

@author: elouen
"""

# pour cadriller les rectangle (braketing technique)
try:
    import jnm.rectint as ri
except ImportError:
    import Eigen_Gyro.jnm.rectint as ri

# usefull library
import numpy as np
import scipy.optimize as sop
from tqdm import trange
try:
    from egy_helpers import epsitg, d_epsitg
except ImportError:
    from Eigen_Gyro.egy_helpers import epsitg, d_epsitg

# class for the linear resolution
class Eigen_solver:
    def __init__(self):
        # Numerical method parameters
        self.num_method(method = "follow_roots")
        
        # Definition of the defaut parameter (define for ITG) / définie aussi la fonction dielectrique au trvers du paramètre instability
        self.parameters({})
        
        # Defaut grid (Half of the grid in Fourier space)
        self.k_grid_regular(64, 64, 16*np.pi, 16*np.pi)
    
    def k_grid_iregular(self, kx, ky):
        self.regular_grid = False
        # 1D kx and ky vector
        self.kx_lst = kx
        self.ky_lst = ky
        # Grid parameter
        self.Nx, self.Ny = len(kx), len(ky)
        if (len(kx)>1 and len(ky)>1):
            self.Lx, self.Ly = np.min(kx[kx>0]), np.min(ky[ky>0])
        elif len(kx)==1:
            self.Lx, self.Ly = 0, np.min(ky[ky>0])
        elif len(ky)==1:
            self.Lx, self.Ly = np.min(kx[kx>0]), 0
        
    def k_grid_regular(self, Nx, Ny, Lx, Ly):
        self.regular_grid = True
        # Grid parameter
        self.Nx, self.Ny = Nx, Ny
        self.Lx, self.Ly = Lx, Ly
        # Grid by defaut for a spectral simulation
        dkx, dky = 2*np.pi/Lx, 2*np.pi/Ly
        self.kx_lst = np.arange(0, Nx/2)*dkx
        self.ky_lst = np.arange(0, Ny/2)*dky
    
    def parameters(self, dict_param, instability = "ITG"):
        self.instability = "ITG" # some standard instability dispersion relation are present, but this code could accept a tuned dielectric function
        
        if instability == "ITG":
            # get the parameters for a ITG instability
            Ln = dict_param.get("Ln", 1.0)
            LT = dict_param.get("LT", 0.4)
            LB = dict_param.get("LB", 5.0)
            kpar = dict_param.get("kpar", 0.01)
            Te = dict_param.get("Te", 1.0)
            Ti = dict_param.get("Ti", 1.0)
            # define the usefull dimensionless parameters to compute the dielectric function
            self.dict_param = {"tau" : dict_param.get("tau", Te/Ti),
                               "eta" : dict_param.get("eta", Ln/LT),
                               "kpar*Ln" : dict_param.get("kpar*Ln", kpar*Ln),
                               "Ln/LB" : dict_param.get("Ln/LB", Ln/LB)}
            # define the dielectric function from egy_helpers.py
            self.dielectric_function(epsitg, d_epsitg)
            
        else: # In this case the user has give his own dimensionless parameters that corespond to his tunned dielectric function
            self.dict_param = dict_param
            print("DISCLAIMERS : For a tunned model, the user musst specify the dielectric function and it derivative with '.dielectric_function(eps, d_eps)'")
    
    def get_param(self):
        return self.dict_param
    
    def dielectric_function(self, eps, d_eps):
        self.eps = np.vectorize(eps, excluded=['kx', 'ky', "param"])
        self.d_eps = np.vectorize(d_eps, excluded=['kx', 'ky', "param"])
    
    def eps_real(self, w, kx, ky, param): # formalism with two real number input for self.eps
        om=w[0]+1j*w[1]
        eps=self.eps(om, kx, ky, param)
        return eps.flatten().view(dtype=float)
    
    def num_method(self, method = "follow_roots", eps_error = 0.01, bracket_rectsize = 0.1, ky0 = 0.8, traking_rect = 0.3):
        self.method = method
        self.epsw = eps_error
        self.rs = bracket_rectsize
        self.ky0 = ky0
        self.wrect = traking_rect
        
    def run(self, progress_bar = True, nsols=1, **kwargs):
        # definie le nombre de racine
        self.nsols = nsols
        
        # definition des progress bar
        if (len(self.kx_lst) > 1 and len(self.ky_lst) > 1):
            progress_bar1, progress_bar2 = progress_bar, progress_bar
        elif (len(self.kx_lst) == 1 and len(self.ky_lst) > 1):
            progress_bar1, progress_bar2 = progress_bar, False
        elif (len(self.kx_lst) > 1 and len(self.ky_lst) == 1):
            progress_bar1, progress_bar2 = False, progress_bar
        
        # résolution en fonction de la méthode choisi
        if self.method == "follow_roots":
            self.om_sol = self.follow_roots(progress_bar1, progress_bar2, **kwargs)
        elif self.method == "full_braketing":
            self.om_sol = self.full_braketing(progress_bar1, progress_bar2, **kwargs)
        else:
            raise Exception("Wrong nemerical method name. Chose between 'follow_roots' or 'full_braketing'.")
            
        self.kx_mesh, self.ky_mesh = np.meshgrid(self.kx_lst, self.ky_lst, indexing="ij")
        
        # adimensionlaisation and symetry for implemented case
        if self.instability == "ITG":
            self.om_sol = self.om_sol*np.abs(self.ky_mesh[:, :, np.newaxis])
            # rebuilt the full grid from half of the grid if a regular k-space grid was used
            if self.regular_grid == True:
                self.kx_mesh = np.concatenate((np.flip(-self.kx_mesh, axis=0), self.kx_mesh), axis=0)
                self.ky_mesh = np.concatenate((np.flip(self.ky_mesh, axis=0), self.ky_mesh), axis=0)
                self.om_sol = np.concatenate((np.flip(self.om_sol, axis=0), self.om_sol), axis=0)
            
        return self.om_sol, self.kx_mesh, self.ky_mesh
    
    def follow_roots(self, progress_bar1, progress_bar2, **kwargs):
        # variable temporaire (kx,ky) pour le calcul de valeurs propre (fixé arbitrairement au point initial que l'on va calculer)
        kx = 0 # kx initial
        ky = self.ky0 # ky initial

        # definie la fonction a laquelle on aplique le théorème des résidus / x est une variable à valeur complexe
        fn = lambda om: self.d_eps(om, kx, ky, self.dict_param)/self.eps(om, kx, ky, self.dict_param)
        fn = np.vectorize(fn)

        # om_sol est un array de (nsols*2D) pour sauvegarder les solutions de omega / [kx, ky, roots]
        om_sol = np.zeros((self.kx_lst.shape[0], self.ky_lst.shape[0], self.nsols),dtype=complex)
        self.j_ky0 = np.argmin(np.abs(self.ky_lst-self.ky0)) # indice j corespondant au point de réference ky0 (+1 pour être sur d'avoir d'être au-dessu de ky0)
        idx_sort = np.arange(self.nsols) # idsx_sort v être utile pour tr

        # boucle qui parcourt tout les ky puis tout les kx (sauf l'axe ky=0 qui doit être traité à pars)
        for j in trange(self.ky_lst.shape[0], desc = "ky", disable = not(progress_bar1)):
            for i in trange(self.kx_lst.shape[0], leave = False, desc = "kx", disable = not(progress_bar2)):
                if j == (self.ky_lst.shape[0]-self.j_ky0):
                    continue # si j = (ky_lst.shape[0]-j_ky0) alors on se trouve sur l'axe ky=0
                else:
                    kx, ky = self.kx_lst[i], self.ky_lst[self.j_real(j)]
                
                # si on est sur le premier ky que l'on recherche corespond à ky0
                if(j==0 and i==0):
                    # on définie le premier carré de recherche "rect" (le plus gros qui sera ensuite divisé en carré plus petit) avec deux point / [[omega_0,gamma_0],[delta omega,delta gamma]] 
                    rect=np.array([[-2.0,-2.0],[2.0-1e-3,3.0]]) # set de condition intial contient 4 racine pour kx=0 et ky=0.01
                    rects=[] # "rects" va contenir tout les carré minimal du plan complexe avec une racine à l'interieur
                    
                    # si besoin permet de d'agrandir la taille du carré initial pour avoir nsol racine à l'interieur
                    while(len(rects)<self.nsols):
                        rects = ri.checkrect(fn, rect, rsz = self.rs) # renvoie tout les carré du plan complexe de taille 1x1 (ou moins) contenant une unique racine
                        # si le nombre de carré trouvé ne corespond pas au nombre de racine souhaité, on va répéter la manip en agrandissant le carré initial de recherche
                        rect=rect+([-1,-1],[1,2])
                    
                    # On recherche les racines dans chaque carré avec la méthode de minimisation least_squares
                    om_temp = np.zeros(len(rects), dtype=complex)
                    for l in range(len(rects)):
                        # définie le domaine de recherche ainsi que le guess initial
                        rect=rects[l]
                        om0=rect[0,0]+rect[1,0]/2
                        ombnds=[rect[0,0]-self.epsw,rect[0,0]+rect[1,0]+self.epsw] # borne de recherche celon omega
                        gam0=rect[0,1]+rect[1,1]/2
                        gambnds=[rect[0,1]-self.epsw,rect[0,1]+rect[1,1]+self.epsw] # borne de recherche celon gamma
                        w0=(om0,gam0) # guess initial au millieu de
                        bnds=([ombnds[0],gambnds[0]],[ombnds[1],gambnds[1]]) # bordure de recherche
                        # recherche de la racine avec la fonction epslsq vectorisé car least_scare n'aceptre pas de fonction a valeur complexe
                        res=sop.least_squares(self.eps_real, w0, args=[kx,ky,self.dict_param], bounds=bnds, method='dogbox', **kwargs)
                        om=res.x[0]+1j*res.x[1] # reconstruction de la valeur complexe
                        om_temp[l]=om
                    # si le carré initial contient plus de racine que l'on souhaite on ne garde pas les plus amortie
                    idx_sort = np.flip(np.argsort(np.imag(om_temp))) # on trie les racine par niveaux d'amortissement (du plus fiable au plus fort)
                    om_sol[i,self.j_real(j),:] = om_temp[idx_sort][:self.nsols] # sauvegarde les nsols racines les moins amorties
                        
                # dans le cas où l'on connais la solution pour le ky précédent on va réutiliser un carré centré sur la solution précédente
                else:
                    # si on se trouve sur l'axe kx=0 (nouvelle ligne de ky_list)
                    if i==0:
                        if j <= (self.ky_lst.shape[0]-self.j_ky0):
                            # si l'on se trouve au-dessus de ky0 ou utilise le point inferieur (ky-dky)
                            i_ref, j_ref = i, self.j_real(j)-1
                        else:
                            # si l'on se trouve en-dessous de ky0 ou utilise le point supérieur (ky+dky)
                            i_ref, j_ref = i, self.j_real(j)+1
                    else: # sinon on utilise la solution du point à gauche (en kx-dkx)
                        i_ref, j_ref = i-1, self.j_real(j)
                    
                    
                    # on cherche chaque racine en partant d'un carré s=centré sur l'ancienne solution
                    for l in range(self.nsols):
                        # on cherche la solution dans le carré centré sur la racine précédente (i_ref, j_ref) avec une largeur "wrect"
                        om0=np.real(om_sol[i_ref, j_ref ,l])
                        ombnds=[om0-self.wrect,om0+self.wrect]
                        gam0=np.imag(om_sol[i_ref, j_ref ,l])
                        gambnds=[gam0-self.wrect,gam0+self.wrect]
                        w0=(om0,gam0)
                        bnds=([ombnds[0],gambnds[0]],[ombnds[1],gambnds[1]])
                        res=sop.least_squares(self.eps_real, w0, args=[kx,ky,self.dict_param], bounds=bnds, method='dogbox', **kwargs)
                        om=res.x[0]+1j*res.x[1]
                        om_sol[i,self.j_real(j),l]=om
        return om_sol
    
    def full_braketing(self, progress_bar1, progress_bar2, **kwargs):
        # variable temporaire (kx,ky) pour le calcul de valeurs propre (fixé arbitrairement au point initial que l'on va calculer)
        kx, ky = 0.1, 0.1
        
        # definie la fonction a laquelle on aplique le théorème des résidus / x est une variable à valeur complexe
        fn = lambda om: self.d_eps(om, kx, ky, self.dict_param)/self.eps(om, kx, ky, self.dict_param)
        fn = np.vectorize(fn)
        
        # om_sol est un array de (nsols*2D) pour sauvegarder les solutions de omega / [kx, ky, roots]
        om_sol = np.zeros((self.kx_lst.shape[0], self.ky_lst.shape[0], self.nsols),dtype=complex)
        self.j_ky0 = np.argmin(np.abs(self.ky_lst-self.ky0)) # indice j corespondant au point de réference ky0 (+1 pour être sur d'avoir d'être au-dessu de ky0)
        idx_sort = np.arange(self.nsols) # idsx_sort v être utile pour tr

        # boucle qui parcourt tout les ky puis tout les kx (sauf l'axe ky=0 qui doit être traité à pars)
        for j in trange(1, self.ky_lst.shape[0], desc = "ky", disable = not(progress_bar1)):
            for i in trange(self.kx_lst.shape[0], leave = False, desc = "kx", disable = not(progress_bar2)):
                kx, ky = self.kx_lst[i], self.ky_lst[j]
                    
                # on définie le premier carré de recherche "rect" (le plus gros qui sera ensuite divisé en carré plus petit) avec deux point / rect = [[omega_0,gamma_0],[delta_omega,delta_gamma]] 
                if (np.imag(om_sol[i,j-1,0]) >= 0):
                    rect = np.array([[-2.0,-2.0],[2.0-1e-4,3.0]]) # set du carré intial arbitraire qui sera agrandie si il n'y a pas assez de racine à l'interieur
                else:
                    rect = np.array([[-2.0,-2.0],[2.0-1e-4,2.0]]) # si la racine précédente n'est pas instable on ne cherche pas de solution dans la partie gamma>0 pour eviter une erreur de calcul numérique
                rects = []
                
                # scan des carré possédant des racines dans le plan omega/gamma
                while(len(rects)<self.nsols):
                    rects = ri.checkrect(fn, rect, rsz = self.rs)# renvoie tout les carré du plan complexe de taille rsw x rsw (ou moins) contenant une unique racine
                    # si le nombre de carré trouvé ne corespond pas au nombre de racine souhaité, on va répéter la manip en agrandissant le carré initial de recherche
                    rect = rect + ([-1,-1],[1,2.5]) # on agmente la taille de manière plus forte celon gamma négatif pour ne pas louper la possible solution instable
                
                # On recherche les racines dans chaque carré avec la méthode de minimisation least_squares
                om_temp = np.zeros(len(rects), dtype=complex)
                for l in range(len(rects)):
                    # définie le domaine de recherche ainsi que le guess initial
                    rect=rects[l]
                    om0=rect[0,0]+rect[1,0]/2
                    ombnds=[rect[0,0]-self.epsw,rect[0,0]+rect[1,0]+self.epsw] # borne de recherche celon omega
                    gam0=rect[0,1]+rect[1,1]/2
                    gambnds=[rect[0,1]-self.epsw,rect[0,1]+rect[1,1]+self.epsw] # borne de recherche celon gamma
                    w0=(om0,gam0) # guess initial au millieu de
                    bnds=([ombnds[0],gambnds[0]],[ombnds[1],gambnds[1]]) # bordure de recherche
                    # recherche de la racine avec la fonction epslsq vectorisé car least_scare n'aceptre pas de fonction a valeur complexe
                    res=sop.least_squares(self.eps_real, w0, args=[kx,ky,self.dict_param], bounds=bnds, method='dogbox', **kwargs)
                    om=res.x[0]+1j*res.x[1] # reconstruction de la valeur complexe
                    om_temp[l]=om
                    
                # si le carré initial contient plus de racine que l'on souhaite on ne garde pas les plus amortie
                idx_sort = np.flip(np.argsort(np.imag(om_temp))) # on trie les racine par niveaux d'amortissement (du plus fiable au plus fort)
                om_sol[i,j,:] = om_temp[idx_sort][:self.nsols] # sauvegarde les nsols racine les moins amorties
                
        return om_sol
    
    # fonction de passage des indice de boucle "j" au indice réel sur la grille "j_real", pour calculer à partir d'un point arbitraire ky0
    def j_real(self, j):
        if j <= (self.ky_lst.shape[0]-self.j_ky0):
            # si l'on se trouve au-dessus de ky0
            return j+self.j_ky0
        elif j > (self.ky_lst.shape[0]-self.j_ky0): 
            # si l'on se trouve en-dessous de ky0
            return self.ky_lst.shape[0]-j
    
    def save(self, file_output):
        import json
        field_data = {"Nx" : self.Nx,
                    "Ny" : self.Ny,
                    "Lx" : self.Lx,
                    "Ly" : self.Ly,
                    "nsols" : self.nsols,
                    "omega_real" : np.real(self.om_sol).tolist(),
                    "omega_imag" : np.imag(self.om_sol).tolist(),
                    "kx" : self.kx_mesh.tolist(),
                    "ky" : self.ky_mesh.tolist()}
        full_dict = {**self.dict_param, **field_data}
        with open(file_output, "w", encoding="utf-8") as f:
            json.dump(full_dict, f, indent=4)
        print(f"Roots saved in {file_output}")