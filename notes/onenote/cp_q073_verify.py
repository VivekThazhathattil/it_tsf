import numpy as np, sympy as sp
# Q1456 decay of a wavy-wall perturbation over one wavelength
print('exp(-2pi)=',np.exp(-2*np.pi))
# Q1456 mean value check phi=x^2-y^2 (+ 3D: x*y*z) on circle
th=np.linspace(0,2*np.pi,2000,endpoint=False); x0,y0,R=0.3,-0.2,0.7
phi=lambda x,y:x**2-y**2+2*x*y
print('mean',phi(x0+R*np.cos(th),y0+R*np.sin(th)).mean(),phi(x0,y0))
# Q1458 circulation of point vortex
G=2.0
def circ(cx,cy,R,n=20000):
    t=np.linspace(0,2*np.pi,n,endpoint=False); x=cx+R*np.cos(t); y=cy+R*np.sin(t)
    r2=x**2+y**2; u=-G*y/(2*np.pi*r2); v=G*x/(2*np.pi*r2)
    dx=-R*np.sin(t); dy=R*np.cos(t); return np.sum(u*dx+v*dy)*2*np.pi/n
print('Gamma circles',circ(0,0,2),circ(0.5,0.3,1.5),circ(3,0,1))
# Q1475 chain rule Laplacian identity with g(zeta)=zeta^2 + 1/zeta... test phi=Re(z^3) , z=g(zeta)
X,Y=sp.symbols('xi eta',real=True); zt=X+sp.I*Y; z=zt**2+1/zt
phi_=sp.re(sp.expand_complex(z**3+z)) ; print('lap Phi',sp.simplify(sp.diff(phi_,X,2)+sp.diff(phi_,Y,2)))
phi2=sp.re(sp.expand_complex(z))**2-sp.im(sp.expand_complex(z))**2*0  # non harmonic phi=x^2
zs=sp.expand_complex(z); xx=sp.re(zs); yy=sp.im(zs)
Phi=xx**2; lhs=sp.diff(Phi,X,2)+sp.diff(Phi,Y,2); gp=sp.diff(z,X)  # g' real/imag; |g'|^2
gpp=sp.diff(zt**2+1/zt,X); mod=sp.simplify(sp.re(gpp*sp.conjugate(gpp)))
print('ratio lap Phi /(|g\'|^2 * 2)=',sp.simplify(lhs/(2*mod)))
# Q1476 Joukowski
a=1.0; th=np.linspace(0,2*np.pi,4001)
for R in (1.5,):
    zz=R*np.exp(1j*th); zeta=zz+a**2/zz; print('ellipse axes',zeta.real.max(),zeta.imag.max(),R+a*a/R,R-a*a/R)
z0=-0.1+0.1j; Rr=abs(a-z0); zz=z0+Rr*np.exp(1j*th); zeta=zz+a**2/zz
print('R',Rr,'chord',zeta.real.max()-zeta.real.min(),'TE',zeta.real.max(),'LE',zeta.real.min(),'maxthick(vertical range approx)')
xs=np.linspace(zeta.real.min()+1e-3,zeta.real.max()-1e-3,2000); 
up=[];lo=[]
# thickness via vertical extent
from numpy import interp
idx=np.argsort(zeta.real); 
tmax=0
for xv in xs[::10]:
    ys=[]
    for k in range(len(th)-1):
        x1,x2=zeta.real[k],zeta.real[k+1]
        if (x1-xv)*(x2-xv)<0: ys.append(zeta.imag[k]+(xv-x1)*(zeta.imag[k+1]-zeta.imag[k])/(x2-x1))
    if len(ys)>=2: tmax=max(tmax,max(ys)-min(ys))
print('thickness',tmax)
# angle doubling at z=a: tangent direction of circle there vs image
# Q1473 cylinder
U=1;w=lambda z:U*(1-a**2/z**2); print(w(2),w(2j))
# Q1459 neumann check: phi=U(r+a^2/r)cos th ; d/dr at r=a
r,t=sp.symbols('r t',positive=True); ph=U*(r+a**2/r)*sp.cos(t); print(sp.diff(ph,r).subs(r,a))
