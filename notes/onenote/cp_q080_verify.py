import numpy as np, scipy.linalg as sl
from scipy.integrate import quad
# 1) Rayleigh for U=tanh(y): (U-c)(phi''-a^2 phi)-U'' phi=0 -> generalized eigenproblem for c
N=600; y=np.linspace(-12,12,N); h=y[1]-y[0]; U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
D2=(np.diag(np.ones(N-1),1)-2*np.eye(N)+np.diag(np.ones(N-1),-1))/h**2
def sig(a):
    L=D2-a**2*np.eye(N)
    A=np.diag(U)@L-np.diag(Upp); B=L
    w=sl.eig(A[1:-1,1:-1],B[1:-1,1:-1],right=False); w=w[np.isfinite(w)]
    return a*w.imag.max()
for a in [0.1,0.2,0.445,0.7,0.95,1.05]: print('alpha*delta',a,'sigma/(DU/2delta)',round(sig(a),4))
# 2) ring: velocity at ring from arcs |s|>l: compare with Gamma/(4piR) ln(4R/l)
R=1.0
for l in [1e-2,1e-3]:
    f=lambda p: R*2*R*np.sin(p/2)**2/(4*np.pi*(2*R*np.sin(p/2))**3)
    u=2*quad(f,l/R,np.pi)[0]; print('l',l,u*4*np.pi*R,np.log(4*R/l))
print('cutoff ratio l/a for solid core',0.5*np.exp(0.25),' hollow',0.5*np.e)
# 3) viscous core growth example
G,R,a0,nu=0.01,0.03,3e-3,1e-6
for t in [0,10,30]:
    a=np.sqrt(a0**2+4*nu*t); print(t,a*1e3,'mm U=',G/(4*np.pi*R)*(np.log(8*R/a)-0.25)*100,'cm/s')
# 4) alpha=E/sqrt(Gamma^3 I) thin ring
L=lambda r: np.log(8*r)-7/4
print('alpha=0.33 -> R/a',np.exp(0.33*2*np.sqrt(np.pi)+7/4)/8)
for r in [5,10,20]: print(r,L(r)/(2*np.sqrt(np.pi)))
# 5) slug model
print('Gamma/(Up D) at L/D=4:',0.5*4)
# 6) atmosphere numbers
f=1e-4;print('Ro',10/(f*1e6),'LR km',0.01*1e4/f/1e3,'Bu',(0.01*1e4/(f*1e6))**2)
