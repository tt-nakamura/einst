# references:
#   S. A. Teukolsky, "The Kerr Metric"
#     Classical and Quantum Gravity 32 (2015) 124006
#   S. Bapat, et al., "EinsteinPy"
#     arXiv:2005.11288v1 [qr-qc]

import sympy as sp
from einsteinpy.symbolic import EinsteinTensor, MetricTensor
from time import time

# derivation of Kerr metric using EinsteinPy
t1 = time();
a,t,r,q,phi = sp.symbols('a,t,r,q,phi')
Y = sp.Function('Y')(r)
F = sp.Function('F')(r)
Z = r**2 + a**2 - Y
Sigma = r**2 + a**2*q
m = [[-1 + Z/Sigma, 0, 0, -a*Z/Sigma*(1-q)],
     [0, Sigma/F, 0, 0],
     [0, 0, Sigma/4/q/(1-q), 0],
     [-a*Z/Sigma*(1-q), 0, 0, (r**2 + a**2 + a**2*Z/Sigma*(1-q))*(1-q)]]

metric = MetricTensor(m, (t,r,q,phi))
G = EinsteinTensor.from_metric(metric).tensor()
t2 = time(); print(t2-t1)
print(sp.simplify(G[1,1]))
t3 = time(); print(t3-t2, t3-t1)

#======================================================
# verify that the metric satisfies Einstein equation
t1 = time();
M = sp.symbols('M')
Z = 2*M*r
F = r**2 + a**2 - Z
m = [[-1 + Z/Sigma, 0, 0, -a*Z/Sigma*(1-q)],
     [0, Sigma/F, 0, 0],
     [0, 0, Sigma/4/q/(1-q), 0],
     [-a*Z/Sigma*(1-q), 0, 0, (r**2 + a**2 + a**2*Z/Sigma*(1-q))*(1-q)]]

metric = MetricTensor(m, (t,r,q,phi))
G = EinsteinTensor.from_metric(metric).tensor()
t2 = time(); print(t2-t1)
print(sp.simplify(G))
t3 = time(); print(t3-t2, t3-t1)