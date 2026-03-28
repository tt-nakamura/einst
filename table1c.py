# references:
#   S. A. Teukolsky, "The Kerr Metric"
#     Classical and Quantum Gravity 32 (2015) 124006
#   M. S. Martin and J. Sureda, "Pytearcat"
#     arXiv:2106.15016v3 [qr-qc]

import pytearcat as pt
from time import time

t1 = time()
t,r,q,phi = pt.coords('t,r,q,phi')
a = pt.con('a')
deriv = True

if deriv: # derivation of Kerr metric using Pytearcat
    Y = pt.fun('Y','r')
    F = pt.fun('F','r')
    ds = 'ds2 = \
    -Y/(r**2 + a**2*q)*(dt - a*(1-q)*dphi)**2 \
    + (r**2 + a**2*q)/F*dr**2 \
    + (r**2 + a**2*q)/q/(1-q)/4*dq**2 \
    + (1-q)/(r**2 + a**2*q)*(-a*dt + (r**2 + a**2)*dphi)**2'
else: # verify that the metric satisfies Einstein equation
    M = pt.con('M')
    ds = 'ds2 = \
    -(r**2 - 2*M*r + a**2)/(r**2 + a**2*q)*(dt - a*(1-q)*dphi)**2 \
    + (r**2 + a**2*q)/(r**2 - 2*M*r + a**2)*dr**2 \
    + (r**2 + a**2*q)/q/(1-q)/4*dq**2 \
    + (1-q)/(r**2 + a**2*q)*(-a*dt + (r**2 + a**2)*dphi)**2'

g = pt.metric(ds)
G = pt.einstein()
G.display(aslist=True)
t2 = time(); print(t2-t1)