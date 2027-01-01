import numpy as np, sympy as sp
np.set_printoptions(precision=4, suppress=True)
# Q528 Jordan block and transient growth
M=5.
G=np.array([[1,M],[0,1]]);print('Q528 ||G^n||_2 n=1,10,100:',[np.linalg.norm(np.linalg.matrix_power(G,n),2) for n in (1,10,100)])
G2=np.array([[0.9,10],[0,0.8]]);nm=[np.linalg.norm(np.linalg.matrix_power(G2,n),2) for n in range(0,200)]
print('Q528 rho',max(abs(np.linalg.eigvals(G2))),'max norm',max(nm),'at n',int(np.argmax(nm)),'n=200 norm',np.linalg.norm(np.linalg.matrix_power(G2,200),2))
# Q530 Neumann matrix
N=10;dx=1/N;L=np.zeros((N+1,N+1))
for j in range(1,N): L[j,j-1:j+2]=[1,-2,1]
L[0,:2]=[-2,2];L[N,N-1:]=[2,-2];L/=dx**2
ev=np.sort(np.linalg.eigvals(L).real);print('Q530 eig min,max',ev[0],ev[-1],'-4/dx2',-4/dx**2,'-4/dx2 cos^2(pi/2N)',-4/dx**2*np.cos(np.pi/(2*N))**2, ev[-2])
print(' imag max',abs(np.linalg.eigvals(L).imag).max(), 'L1',abs(L@np.ones(N+1)).max())
r=0.5;print(' FTCS r=.5 rho',max(abs(np.linalg.eigvals(np.eye(N+1)+r*dx**2*L))),' r=.55',max(abs(np.linalg.eigvals(np.eye(N+1)+.55*dx**2*L))))
print(' Neumann eigs analytic -4/dx2 sin^2(m pi/2N), m=0..N: max err',abs(np.sort(-4/dx**2*np.sin(np.arange(N+1)*np.pi/(2*N))**2)-ev).max())
# Q529 2D laplacian eigenvalue check
Nx=Ny=8;dx=1/Nx
D=lambda n:(np.diag(-2*np.ones(n-1))+np.diag(np.ones(n-2),1)+np.diag(np.ones(n-2),-1))/(1/n)**2
L2=np.kron(np.eye(Ny-1),D(Nx))+np.kron(D(Ny),np.eye(Nx-1))
e=np.sort(np.linalg.eigvalsh(L2));m=np.arange(1,Nx);lam=np.sort((-4*Nx**2*np.sin(m[:,None]*np.pi/(2*Nx))**2-4*Ny**2*np.sin(m[None,:]*np.pi/(2*Ny))**2).ravel())
print('Q529 2D eig err',abs(e-lam).max(),'lam_min',e[0], 'Gershgorin bound',-8*Nx**2)
# Q534 FTCS modified eq coefficients
th,lam_,c,dx_=sp.symbols('theta lambda c dx',positive=True)
G=1-sp.I*lam_*sp.sin(th)
# omega dt = i ln G ; modified eq: u_t + c u_x = nu u_xx + mu u_xxx -> ln G/dt = -i c k - nu k^2 + i mu k^3 (since u_xxx -> -i k^3 u)
lnG=sp.series(sp.log(G),th,0,4).removeO()
lnG=sp.expand(lnG)
# theta=k dx, dt=lam dx/c => ln G /dt = c/(lam dx) lnG
f=sp.expand(c/(lam_*dx_)*lnG.subs(th,sp.Symbol('k')*dx_))
k=sp.Symbol('k')
print('Q534 coefficient k^2 (=-nu):',sp.simplify(f.coeff(k,2)),'  k^3 coeff (=i*mu):',sp.simplify(f.coeff(k,3)))
# Q535 Lax-Friedrichs: G=cos th - i lam sin th ; |G|^2
Glf=sp.cos(th)-sp.I*lam_*sp.sin(th);lnG=sp.expand(sp.series(sp.log(Glf),th,0,3).removeO())
f=sp.expand(c/(lam_*dx_)*lnG.subs(th,k*dx_));print('Q535 LF k^2 coeff:',sp.simplify(f.coeff(k,2)),' expected -(dx^2/2dt)(1-lam^2)=',sp.simplify(-(c*dx_/(2*lam_))*(1-lam_**2)))
# Q535/Q537/Q536 amplitude tables
th_=np.array([np.pi/8,np.pi/4,np.pi/2,np.pi])
for lam0 in (0.5,0.9):
    up=np.abs(1-lam0*(1-np.exp(-1j*th_)));lw=np.abs(1-1j*lam0*np.sin(th_)-lam0**2*(1-np.cos(th_)));lf=np.abs(np.cos(th_)-1j*lam0*np.sin(th_));ft=np.sqrt(1+lam0**2*np.sin(th_)**2)
    print('lam',lam0,'upwind',up,'LW',lw,'LF',lf,'FTCS',ft)
    print('  check |G|^2 formulas', abs(up**2-(1-2*lam0*(1-lam0)*(1-np.cos(th_)))).max(), abs(lw**2-(1-lam0**2*(1-lam0**2)*(1-np.cos(th_))**2)).max())
# phases: cp/c = -arg(G)/(lam theta)
def cp(Gv,lam0,t): return -np.angle(Gv)/(lam0*t)
for lam0 in (0.5,):
    up=1-lam0*(1-np.exp(-1j*th_));lw=1-1j*lam0*np.sin(th_)-lam0**2*(1-np.cos(th_));ft=1-1j*lam0*np.sin(th_)
    print('cp/c upwind',cp(up,lam0,th_),'LW',cp(lw,lam0,th_),'FTCS',cp(ft,lam0,th_))
# Q539 series
t=sp.Symbol('t');print('Q539 series',sp.series(sp.atan(lam_*sp.sin(t))/(lam_*t),t,0,4))
# Q542 BE/CN advection
for lam0 in (0.5,2.0): print('Q542 BE central |G|',(1/np.sqrt(1+lam0**2*np.sin(th_)**2)),'CN |G|',abs((1-0.5j*lam0*np.sin(th_))/(1+0.5j*lam0*np.sin(th_))))
# Q540 modified wavenumber 2nd, 4th order central
T=np.linspace(0.01,np.pi,400);k2=np.sin(T);k4=(8*np.sin(T)-np.sin(2*T))/6
for tol in (0.01,):
    print('Q540 theta where rel err <1%: 2nd',T[np.argmax(abs(k2/T-1)>tol)]/np.pi,'4th',T[np.argmax(abs(k4/T-1)>tol)]/np.pi)
# Q543 step test
def run(scheme,lam0,Nx=200,nt=100):
    x=np.arange(Nx);u=(x>=60)&(x<100);u=u.astype(float)
    for _ in range(nt):
        um=np.roll(u,1);up_=np.roll(u,-1)
        if scheme=='up':u=u-lam0*(u-um)
        else:u=u-lam0/2*(up_-um)+lam0**2/2*(up_-2*u+um)
    return u
for s in ('up','lw'):
    u=run(s,0.5);print('Q543',s,'min',u.min().round(3),'max',u.max().round(3))
# Q544/549 stiffness ratio
for N in (10,20,40,80):
    m=np.arange(1,N);l=4*N**2*np.sin(m*np.pi/(2*N))**2;print('Q549 N',N,'ratio',l.max()/l.min(),' ~4N^2/pi^2',4*N**2/np.pi**2*(1)/(1),'(pi^2 N^2*..)',4*N**2/np.pi**2)
# Q545-548
z=np.array([-1e6,-100,-10]);print('Q548 R_CN(z)',(1+z/2)/(1-z/2),'R_BE',1/(1-z),'FE 1+z',1+z)
zz=np.random.randn(100000)*5+1j*np.random.randn(100000)*5;zz=zz[zz.real<=0];print('Q547 max|R_BE| LHP',np.abs(1/(1-zz)).max(),'Q548 max |R_CN|',np.abs((1+zz/2)/(1-zz/2)).max())
# Q550 cost
alpha=1;dx=1/100;T=0.1;dtex=dx**2/(2*alpha);print('Q550 explicit steps',T/dtex,'dtex',dtex)
# BE heat decay: mode m=N-1, dt = 1e-3 (dt/dx2=10)
r=10;th=np.pi*99/100;print('Q550 BE G',1/(1+4*r*np.sin(th/2)**2),'CN G',(1-2*r*np.sin(th/2)**2)/(1+2*r*np.sin(th/2)**2),'FE',1-4*r*np.sin(th/2)**2)
