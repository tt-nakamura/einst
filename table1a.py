# reference:
#   S. A. Teukolsky, "The Kerr Metric"
#     Classical and Quantum Gravity 32 (2015) 124006

import sympy as sp
from einst import einst
from time import time

# derivation of Kerr metric using einst.py
t1 = time();
a,t,r,q,phi = sp.symbols('a,t,r,q,phi')
F = sp.Function('F')(r)
Y = sp.Function('Y')(r)
Sigma = sp.sqrt(r**2 + a**2 * q)
L0 = sp.sqrt(Y)/Sigma
L1 = Sigma/sp.sqrt(F)
L2 = Sigma/sp.sqrt(q*(1-q))/2
L3 = sp.sqrt(1-q)/Sigma
L = [[L0, 0, 0, -a*(1-q)*L0],
     [0, L1, 0, 0],
     [0, 0, L2, 0],
     [-a*L3, 0, 0, (r**2 + a**2)*L3]]

G = einst(L,(t,r,q,phi))
t2 = time(); print(t2-t1)
print(sp.simplify(G[1,1]))
t3 = time(); print(t3-t2, t3-t1)

#===============================================
# verify that the metric satisfies Einstein equation
t1 = time()
M = sp.symbols('M')
F = r**2 - 2*M*r + a**2
L0 = sp.sqrt(F)/Sigma
L1 = Sigma/sp.sqrt(F)
L[0][0],L[0][3] = L0, -a*(1-q)*L0
L[1][1] = L1

G = einst(L,(t,r,q,phi))
t2 = time(); print(t2-t1)
for i in range(4):
    for j in range(i,4):
        print(sp.simplify(G[i,j]))
t3 = time(); print(t3-t2, t3-t1)