# references:
#   S. A. Teukolsky, "The Kerr Metric"
#     Classical and Quantum Gravity 32 (2015) 124006
#   W. Czaja, et al., "GraviPy"
#     https://github.com/wojciechczaja/GraviPy

import sympy as sp
from gravipy.tensorial import Coordinates,MetricTensor,Christoffel,Ricci,Einstein,All
from time import time

# derivation of Kerr metric using GraviPy
t1 = time()
a,t,r,q,phi = sp.symbols('a,t,r,q,phi')
x = Coordinates('x', [t,r,q,phi])
Y = sp.Function('Y')(r)
F = sp.Function('F')(r)
Z = r**2 + a**2 - Y
Sigma = r**2 + a**2*q
m = [[-1 + Z/Sigma, 0, 0, -a*Z/Sigma*(1-q)],
     [0, Sigma/F, 0, 0],
     [0, 0, Sigma/4/q/(1-q), 0],
     [-a*Z/Sigma*(1-q), 0, 0, (r**2 + a**2 + a**2*Z/Sigma*(1-q))*(1-q)]]
g = MetricTensor('g', x, sp.Matrix(m))
C = Christoffel('Gamma', g)
R = Ricci('R', g)
G = Einstein('G', R)
print(G(1,1).simplify())
t2 = time(); print(t2-t1)

#===================================================
# verify that the metric satisfies Einstein equation
t1 = time()
M = sp.symbols('M')
Z = 2*M*r
F = r**2 + a**2 - Z
m = [[-1 + Z/Sigma, 0, 0, -a*Z/Sigma*(1-q)],
     [0, Sigma/F, 0, 0],
     [0, 0, Sigma/4/q/(1-q), 0],
     [-a*Z/Sigma*(1-q), 0, 0, (r**2 + a**2 + a**2*Z/Sigma*(1-q))*(1-q)]]
g = MetricTensor('g', x, sp.Matrix(m))
C = Christoffel('Gamma', g)
R = Ricci('R', g)
G = Einstein('G', R)
print(G(All,All))
t2 = time(); print(t2-t1)