# reference:
#   C. W. Misner, K.S. Thorne and J. A. Wheeler
#   "Gravitation" section 14.6

import numpy as np
import sympy as sp
from OneForm import OneForm

def einst(L,x):
    """ compute Einstein tensor by Cartan's method
    L: 4x4 matrix of sympy symbols, shape(4,4)
      omega[i] = sum_{j=0}^3 L[i,j] dx^j (i=0,1,2,3)
      are orthonomal basis one-forms
    x: 1d-array of sympy symbols, shape(4,)
      x[0] = time coordinate,
      x[i] = space coordinates (i=1,2,3)
    return G: 4x4 matrix of sympy symbols, shape(4,4)
      G[i,j] = einstein tensor G^i_j
    """
    OneForm.init(L,x) # set basis one-forms
    c = [OneForm(w).diff() for w in np.diag([-1,1,1,1])]
    c = (c - np.moveaxis(c,0,2)
           - np.moveaxis(c,0,1))/sp.S(2) # eq.(14.33) of MTW
    c[0] = -c[0] # raise first index (Gamma^i_jk)
    W = [[OneForm(a) for a in b] for b in c] # omega^i_j
    WW = np.dot(W,W) # omega^i_k \wedge omega^k_j

    R = np.zeros((4,4,4,4), dtype='object') # Riemann tensor
    for j in range(1,4):
        for i in range(j):
            R[i,j] = W[i][j].diff() + WW[i,j] # eq.(14.34) of MTW
            R[j,i] = -R[i,j] # R^{ik}_{jl}

    i = np.r_[0:4]
    G = np.sum(R[i,:,i], axis=0) # Ricci^i_j
    G[i,i] -= np.sum(G[i,i])/sp.S(2) # R^i_j - (R/2)\delta^i_j
    return G