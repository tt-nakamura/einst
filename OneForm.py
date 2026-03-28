# reference:
#   C. W. Misner, K.S. Thorne and J. A. Wheeler
#   "Gravitation" section 14.5

import sympy as sp
import numpy as np

class OneForm: # differential one-form
    @staticmethod
    def init(L,x):
        """
        L: 4x4 matrix of sympy symbols, shpae(4,4)
          omega[i] = sum_{j=0}^3 L[i,j] dx^j (i=0,1,2,3)
          are orthonormal basis one-forms
        x: 1d-array of sympy symbols, shape(4)
          x[0] = time coordinate,
          x[i] = space coordinates (i=1,2,3)
        """
        M = sp.Matrix.inv(sp.Matrix(L))
        OneForm.L = np.asarray(L)
        OneForm.M = np.asarray(M) # inverse matrix of L
        OneForm.x = x 

    def __init__(a,c): a.c = np.asarray(c) # set components

    def __mul__(a,b): # wedge product of a and b
        c = np.outer(a.c, b.c)
        return c - c.T # 2-form as matrix
 
    def diff(a): # differential of a (2-form)
        """
        a = a[i] omega[i] = a[i] L[i,j] dx^j
        da = d(a[i] L[i,j])/dx^k dx^k \wedge dx^j
           = D[m,n] omega[m] \wedge omega[n] where
           D[m,n] = d(a[i] L[i,j])/dx^k M[k,m] M[j,n]
        return D[m,n] as matrix
        """
        d = [[sp.diff(y,x) for y in np.dot(a.c, a.L)]
                           for x in a.x]
        d = np.dot(np.dot(a.M.T, d), a.M)
        return d - d.T