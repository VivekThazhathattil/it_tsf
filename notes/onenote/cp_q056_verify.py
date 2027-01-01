import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import norm
d=0.05; h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
C=1-h(d)
def E0(r): return r-(1+r)*np.log2(d**(1/(1+r))+(1-d)**(1/(1+r)))
def Er(R,rmax=1): 
    r=minimize_scalar(lambda r:-(E0(r)-r*R),bounds=(0,rmax),method='bounded'); return -r.fun,r.x
z=2*np.sqrt(d*(1-d)); R0=1-np.log2(1+z)
dE0=(E0(1e-6)-E0(0))/1e-6
rc=(E0(1)-0)  # placeholder
Rcr=(E0(1+1e-6)-E0(1-1e-6))/2e-6  # dE0/drho at 1
Rcr=(E0(1+1e-6)-E0(1-1e-6))/2e-6
print('C',C,'R0',R0,'z',z,'E0 slope0',dE0,'Rcr',Rcr)
def Esp(R):
    q=brentq(lambda q:1-h(q)-R,d,0.5-1e-12); return q*np.log2(q/d)+(1-q)*np.log2((1-q)/(1-d)),q
for R in [0.1,0.3,0.5,0.65,0.7]:
    print(R,'Er',Er(R),'Esp',Esp(R),'Er(rho<=inf)',Er(R,50)[0])
# V
V=d*(1-d)*np.log2((1-d)/d)**2; print('V',V)
for R in [0.65,0.7]: print('parab',R,(C-R)**2/(2*V*np.log(2)))
# Gaussian
def G0(r,A): return 0.5*r*np.log2(1+A/(1+r))
A=3.0; Cg=0.5*np.log2(1+A); print('Cg',Cg,'slope',(G0(1e-6,A))/1e-6)
for R in [0.5,0.8,0.95]:
    r=minimize_scalar(lambda r:-(G0(r,A)-r*R),bounds=(0,1),method='bounded'); print(R,-r.fun,r.x)
# blocklength
Pe=1e-6
for R in [0.5,0.65,0.7]:
    E=Er(R)[0]; print('R',R,'E',E,'n exp',np.log2(1/Pe)/E)
    # normal approx: R = C - sqrt(V/n)Q^-1(eps)+log2 n/(2n)
    f=lambda n:C-np.sqrt(V/n)*norm.isf(Pe)+np.log2(n)/(2*n)-R
    print(' n normal',brentq(f,20,1e7))
print(np.log(1e-6)*-1)
