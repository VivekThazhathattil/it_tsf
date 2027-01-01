import numpy as np, scipy.linalg as sl
np.seterr(all='ignore')
def lap(N,dx): 
    return (np.diag(-2*np.ones(N-1))+np.diag(np.ones(N-2),1)+np.diag(np.ones(N-2),-1))/dx**2
# Q493
print("Q493")
for lab,r,sch in [("F.4",.4,'F'),("F.5",.5,'F'),("F.6",.6,'F'),("CN10",10,'CN')]:
    row=[]
    for N in [10,20,40,80]:
        dx=1/N; x=np.linspace(0,1,N+1); dt=r*dx**2; n=int(round(.1/dt)); dt=.1/n; rr=dt/dx**2
        u=np.sin(np.pi*x)+1e-6*(-1.0)**np.arange(N+1); u[0]=u[-1]=0
        if sch=='F':
            for _ in range(n): u[1:-1]=u[1:-1]+rr*(u[2:]-2*u[1:-1]+u[:-2])
        else:
            L=lap(N,dx);I=np.eye(N-1);A=I-dt/2*L;B=I+dt/2*L;v=u[1:-1]
            for _ in range(n): v=np.linalg.solve(A,B@v)
            u[1:-1]=v
        row.append(np.abs(u-np.exp(-np.pi**2*.1)*np.sin(np.pi*x)).max())
    print(lab,["%.2g"%e for e in row])
# Q494a
N=60;dx=1/N;xh=(np.arange(N)+.5)*dx;a=lambda x:1+.9*np.sin(2*np.pi*x)
xi=np.arange(1,N)*dx
ap=a(xi+dx/2);am=a(xi-dx/2)
L=(np.diag(-(ap+am))+np.diag(ap[:-1],1)+np.diag(am[1:],-1))/dx**2
print("Q494",np.linalg.eigvalsh((L+L.T)/2).min() if False else np.sort(np.linalg.eigvals(L).real)[0], -4*1.9/dx**2, 2/(4*1.9/dx**2), dx**2/(2*1.9))
# Q496
print("Q496")
N=100;dx=1/N;x=np.arange(1,N)*dx;L=lap(N,dx);I=np.eye(N-1)
for r in [.5,5,50]:
    dt=r*dx**2;u0=(x<.5)*1.0
    ub=np.linalg.solve(I-dt*L,u0);uc=np.linalg.solve(I-dt/2*L,(I+dt/2*L)@u0)
    v=uc.copy()
    for _ in range(4): v=np.linalg.solve(I-dt/2*L,(I+dt/2*L)@v)
    print(r,ub.min(),uc.min(),v.min())
# Rannacher r=50
dt=50*dx**2;u0=(x<.5)*1.0;v=u0
for _ in range(2): v=np.linalg.solve(I-dt*L,v)
v=np.linalg.solve(I-dt/2*L,(I+dt/2*L)@v);print("rannacher",v.min())
# Q528
G=np.array([[.9,10],[0,.8]]);print([ (n,np.linalg.norm(np.linalg.matrix_power(G,n),2)) for n in range(1,10)])
print(np.linalg.norm(np.array([[1,5],[0,1]]),2),np.linalg.norm(np.linalg.matrix_power(np.array([[1,5],[0,1.]]),100),2))
# phases
th=np.array([np.pi/8,np.pi/4,np.pi/2,np.pi]);l=.5
G=1-1j*l*np.sin(th)-l**2*(1-np.cos(th));print("LW",abs(G),-np.angle(G)/(l*th))
# Q543 step
N=400;dx=1/N;nu=int(100);u0=np.zeros(N);u0[100:140]=1
for name in ['up','lw']:
    u=u0.copy()
    for _ in range(100):
        um=np.roll(u,1);up_=np.roll(u,-1)
        u=u-l*(u-um) if name=='up' else u-l/2*(up_-um)+l**2/2*(up_-2*u+um)
    print(name,u.min(),u.max())
# Q549
for N in [10,20,40,80]:
    m=np.arange(1,N);lam=np.sin(m*np.pi/2/N)**2;print(N,lam.max()/lam.min())
# Q530
N=10;L=np.zeros((N+1,N+1))
for i in range(1,N):L[i,i-1:i+2]=[1,-2,1]
L[0,:2]=[-2,2];L[N,-2:]=[2,-2];L*=N**2
print(np.sort(np.linalg.eigvals(L).real)[:2],-4*N**2)
# Q484 DG & WENO
print("Q484")
def rk_poly(z,s): 
    if s==3: return 1+z+z**2/2+z**3/6 if False else None
def Rrk(z,order):
    return sum(z**k/np.math.factorial(k) for k in range(order+1)) if hasattr(np,'math') else None
import math
def Rrk(z,o): return sum(z**k/math.factorial(k) for k in range(o+1))
def maxc(eigs,o):
    lo,hi=0,50
    for _ in range(60):
        m=(lo+hi)/2
        ok=np.all(abs(Rrk(m*eigs,o))<=1+1e-12)
        if ok: lo=m
        else: hi=m
    return lo
# DG upwind advection c=1,h=1 with Legendre basis
from numpy.polynomial import legendre as Lg
def dgmat(p):
    n=p+1;M=np.diag([2/(2*i+1) for i in range(n)]);S=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            # int phi_i' phi_j
            c=Lg.legder(np.eye(n)[i]);S[i,j]=Lg.legint(Lg.legmul(c,np.eye(n)[j]),lbnd=-1)
            S[i,j]=Lg.legval(1,Lg.legint(Lg.legmul(c,np.eye(n)[j]),lbnd=-1))
    one=np.ones(n);alt=np.array([(-1)**i for i in range(n)])
    return M,S,one,alt
for p in range(6):
    M,S,one,alt=dgmat(p);n=p+1
    # semi-discrete: M u' = (2/h)[ S^T u ... ] with h=2 ref; element 1/h scaling: du/dt = -(c) ... use periodic Fourier mode phase
    def A(th):
        # M u_j' = c*(S^T u_j - one one^T u_j + one alt^T u_{j-1}) in reference coordinates (h=2 -> factor 1)
        Sm=S.T if False else S
        K=(S.T if False else (S).T)
        return None
    best=0;bestc=1e9
    # eigenvalues over theta
    allev=[]
    for th_ in np.linspace(0,np.pi,181):
        B=np.zeros((n,n),complex)
        # advection: u_t + u_x=0 on [-1,1], weak form: M u' = S u?? sign: int phi_i u_x... derive: M u' = (S^T) u - [phi_i u^*]
        B=-(0)  
        K=np.zeros((n,n))
        for i in range(n):
            for j in range(n):
                K[i,j]=Lg.legval(1,Lg.legint(Lg.legmul(Lg.legder(np.eye(n)[i]),np.eye(n)[j]),lbnd=-1))  # int phi_i' phi_j
        # int phi_i' u = [phi_i u]-... : M u' = int phi_i' u - phi_i(1)u(1)+phi_i(-1)u^-(-1)
        Kd=np.array([[ (lambda c:Lg.legval(1,c)-Lg.legval(-1,c))(Lg.legint(Lg.legmul(Lg.legder(np.eye(n)[i]),np.eye(n)[j]))) for j in range(n)] for i in range(n)])
        Pm=np.array([Lg.legval(-1,np.eye(n)[i]) for i in range(n)])
        Pp=np.array([Lg.legval(1,np.eye(n)[i]) for i in range(n)])
        Bm=Kd-np.outer(Pp,Pp)+np.exp(-1j*th_)*np.outer(Pm,Pp)
        allev.append(np.linalg.eigvals(np.linalg.inv(M)@Bm))
    ev=np.concatenate(allev)  # h=2, c=1: rate*h/c = 2*|ev|
    ev=ev*2/1  # scale to units of c/h... eigenvalue*h/c with h=2
    ev=ev/2*2
    print(p,"rho*h/c=",np.abs(ev).max()/2*2/2*2 if False else np.abs(ev).max()/1)
    if p<=3:
        e=ev/2  # eigenvalue in units c/h*... dt*ev with dt=C*h/c -> z=C*(ev*h/c)
        print("  maxC",maxc(ev/2*2/ (2) *1 if False else ev,p+1 if p>0 else 1))
