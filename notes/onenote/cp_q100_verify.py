import numpy as np, scipy.linalg as sl, sympy as sp
# 1 OS plane Poiseuille Re=1e4 alpha=1 (Chebyshev collocation, row replacement)
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def os_eig(Re,al,N=100):
    D,y=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1); U=np.diag(1-y**2); Upp=np.diag(-2*np.ones(N+1))
    B=D2-al**2*I; A=U@B-Upp-(D4-2*al**2*D2+al**4*I)/(1j*al*Re)
    A=A.astype(complex); B=B.astype(complex)
    for r,row in zip([0,1,N-1,N],[I[0],D[0],D[N],I[N]]): A[r]=row; B[r]=0
    # fix ordering: rows 0,N value; rows 1,N-1 derivative
    A[1]=D[0]; A[N-1]=D[N]; A[0]=I[0]; A[N]=I[N]
    ev=sl.eig(A,B,right=False); ev=ev[np.isfinite(ev)&(abs(ev)<5)]; return ev[np.argmax(ev.imag)]
print('OS c(Re=1e4,al=1)=',os_eig(1e4,1.0))
# 2 model dispersion omega=U k+i(mu-D k^2): temporal vs spatial
U,D,mu=1.0,0.1,0.5
om=0.0  # real frequency
# D k^2 + i(U k - om)... solve  om = U k + i(mu - D k^2)
r=np.roots([-1j*D,U,1j*mu-om]); print('spatial k for om=0:',r)
print('absolute threshold U^2/4D =',U**2/(4*D),' mu=',mu)
# saddle: d omega/dk=0 -> U-2iDk=0
k0=U/(2j*D); w0=U*k0+1j*(mu-D*k0**2); print('k0,w0',k0,w0,' w0i=mu-U^2/4D=',mu-U**2/4/D)
for mu2 in (2.0,3.0): k0=U/(2j*D);print(mu2,(U*k0+1j*(mu2-D*k0**2)).imag)
# temporal growth at real k, and spatial rate alpha_i at real omega (max temporal wi at k=0 = mu)
# 3 Blasius
print('Re_x crit', (520/1.7208)**2, 'dstar growth', 1.7208/(2*np.sqrt((520/1.7208)**2)))
print('parallel: alpha*delta*=0.3 -> lambda/delta*=',2*np.pi/0.3, ' change over lambda', 1.7208/(2*np.sqrt(91300))*2*np.pi/0.3*1.0)
# 4 Landau
from scipy.integrate import solve_ivp
s,w=0.1,1.0
f=lambda t,z:[ (s+1j*w)*z[0]-(1+0.5j)*abs(z[0])**2*z[0]]
sol=solve_ivp(lambda t,z:[(s+1j*w)*z[0]-abs(z[0])**2*z[0]],[0,400],[1e-4+0j],rtol=1e-9,atol=1e-12); print('Landau amp',abs(sol.y[0,-1]),np.sqrt(s))
# 5 LGLE wavemaker
n=600; L=60; x=np.linspace(-L,L,n); h=x[1]-x[0]
nu,g=2.0,1.0
mu0,mu2=1.6,0.04
mux=mu0-mu2*(x/1.0)**2/2*0+ -mu2*x**2/2
mux=mu0-0.5*mu2*x**2*1.0
Dx=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h); Dxx=(np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)-2*np.eye(n))/h**2
Lm=-nu*Dx+g*Dxx+np.diag(mux)
w_,vl,vr=sl.eig(Lm,left=True,right=True); i=np.argmax(w_.real); print('LGLE eig',w_[i],'local abs growth max',mu0-nu**2/(4*g))
q=vr[:,i]; a=vl[:,i]
xs=lambda v:x[np.argmax(abs(v))]
W=abs(q)*abs(a); print('direct peak x',xs(q),'adjoint peak x',xs(a),'wavemaker peak x',xs(W))
# 6 Lamb-Oseen azimuthal eq
r_,t_,nu_,G=sp.symbols('r t nu Gamma',positive=True)
uth=G/(2*sp.pi*r_)*(1-sp.exp(-r_**2/(4*nu_*t_)))
res=sp.diff(uth,t_)-nu_*(sp.diff(uth,r_,2)+sp.diff(uth,r_)/r_-uth/r_**2); print('Lamb-Oseen residual',sp.simplify(res))
# also radial: dp/dr = rho u^2/r positive
# 7 Euler normal Jacobian eigenvalues, 3D, n=x
g_,rho,u,v,w3,p=1.4,1.2,30.,5.,-2.,1e5
c=np.sqrt(g_*p/rho); E=p/(g_-1)+0.5*rho*(u*u+v*v+w3*w3); 
Q=sp.symbols('q0:5'); r0,m1,m2,m3,e=Q
pe=(g_-1)*(e-(m1**2+m2**2+m3**2)/(2*r0)); F=sp.Matrix([m1,m1**2/r0+pe,m1*m2/r0,m1*m3/r0,(e+pe)*m1/r0])
J=F.jacobian(sp.Matrix(Q)); sub=dict(zip(Q,[rho,rho*u,rho*v,rho*w3,E]))
ev=np.sort(np.linalg.eigvals(np.array(J.subs(sub).evalf(),dtype=float)).real); print('eig',ev,'u-c,u,u+c',u-c,u,u+c,'c',c)
for un in (-1.5*c,-0.4*c,0.4*c,1.5*c): print('un/c',un/c/1,'incoming count (lam<0 with outward n):',sum(l<0 for l in [un-c,un,un,un,un+c]))
# 8 Q criterion
S=lambda G_:0.5*(G_+G_.T); Om=lambda G_:0.5*(G_-G_.T)
for nm,Gm in (('shear',np.array([[0,1.],[0,0]])),('rot',np.array([[0,-1.],[1,0]]))): print(nm,0.5*(np.sum(Om(Gm)**2)-np.sum(S(Gm)**2)))
print('rough dU+',(1/0.41)*np.log(100)-3.5, ' 3mm spacing',100*1.5e-5/0.5)
print('lift-up',0.002*20/0.5)
