import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sympy as sy
np.set_printoptions(precision=5, linewidth=150)
def T(n): return sp.diags([-1,2,-1],[-1,0,1],shape=(n,n)).toarray()
# Q403/404/407: 1D CN matrices
N=30; r=100.; L=-T(N); A=np.eye(N)+r/2*T(N); B=np.eye(N)-r/2*T(N)
ev=np.linalg.eigvalsh(A); j=np.arange(1,N+1); print('Q407 eig A match',np.allclose(np.sort(ev),np.sort(1+2*r*np.sin(j*np.pi/(2*(N+1)))**2)),ev.min(),ev.max())
print('Q403 ||A^-1 B||_2',np.linalg.norm(np.linalg.solve(A,B),2))
Fm=np.eye(N)-r*T(N); print('Q404 FTCS rho r=100',max(abs(np.linalg.eigvalsh(Fm))))
for rr in (0.49,0.51): print('FTCS rho',rr,max(abs(np.linalg.eigvalsh(np.eye(N)-rr*T(N)))))
th=np.pi*(N)/(N+1); print('xi_CN theta->pi r=100',(1-2*r*np.sin(th/2)**2)/(1+2*r*np.sin(th/2)**2),'BE',1/(1+4*r*np.sin(th/2)**2))
# Q409: convergence of CN for heat eq u=sin(pi x)exp(-pi^2 t), alpha=1, T=0.1, dt=dx
def cn(M,dt,Tf=0.1):
    h=1/M; x=np.linspace(0,1,M+1)[1:-1]; n=M-1; rr=dt/h**2; Tm=T(n)
    A=np.eye(n)+rr/2*Tm; B=np.eye(n)-rr/2*Tm; u=np.sin(np.pi*x); s=int(round(Tf/dt))
    for _ in range(s): u=np.linalg.solve(A,B@u)
    return np.abs(u-np.sin(np.pi*x)*np.exp(-np.pi**2*Tf)).max()
e=[cn(M,1/M*1.0*0.1*10/ (10) ) for M in (10,20,40,80)] if False else None
errs=[cn(M,0.1/ (M//2) if False else 0.1/M*2) for M in (10,20,40,80)]
print('Q409 errors',errs,'ratios',[errs[i]/errs[i+1] for i in range(3)])
# Q411 trapezoid local error y'=lam y: y(h)=e^{lam h}; R=(1+z/2)/(1-z/2); diff ~ -z^3/12
for z in (0.2,0.1): print('Q411',z,(1+z/2)/(1-z/2)-np.exp(z),z**3/12)
# Q414 series of log xi /dt
a,dt,dx,k=sy.symbols('a dt dx k',positive=True); r_=a*dt/dx**2; s2=sy.sin(k*dx/2)**2; mu=2*r_*s2
om=sy.series(sy.log((1-mu)/(1+mu))/dt,dx,0,6).removeO()
om=sy.simplify(sy.expand(om)); print('Q414 omega(dx series, dt fixed)',sy.series(sy.expand(om),dx,0,5))
w=sy.series(sy.log((1-mu)/(1+mu)),k,0,8).removeO(); print('Q414 coefficients k^2,k^4,k^6 of ln xi/dt:',[sy.simplify(sy.expand(w).coeff(k,p)/dt) for p in (2,4,6)])
# Q415/416 truncation
f=lambda x,y:np.exp(x)*np.sin(y); x0,y0=0.3,0.7
for h in (0.1,0.05,0.025):
    lap=(f(x0+h,y0)+f(x0-h,y0)+f(x0,y0+h)+f(x0,y0-h)-4*f(x0,y0))/h**2
    ex=0; tau=lap-ex; pred=h**2/12*(np.exp(x0)*np.sin(y0)+np.exp(x0)*np.sin(y0))
    print('Q415 h',h,'tau',tau,'pred',pred)
# Q417: Neumann/Robin west boundary, Dirichlet elsewhere, u=exp(x)cos(y)+x*y? Laplacian: u=exp(x)cos(y)+x^2 -> lap=2
def solve(M,kind):
    h=1/M; n=M+1  # nodes i=0..M in x (x=0 west unknown), j interior y 1..M-1 ; Dirichlet at x=1,y=0,1
    ue=lambda x,y:np.exp(x)*np.cos(y)+x**2+x*y; fe=lambda x,y:2+0*x
    ux=lambda x,y:np.exp(x)*np.cos(y)+2*x+y
    a,b=2.,1.
    idx={}; 
    for i in range(0,M):
        for j in range(1,M): idx[(i,j)]=len(idx)
    Am=sp.lil_matrix((len(idx),len(idx))); rhs=np.zeros(len(idx))
    for (i,j),p in idx.items():
        x=i*h;y=j*h; Am[p,p]=-4
        # neighbours
        for (di,dj) in ((1,0),(-1,0),(0,1),(0,-1)):
            ii,jj=i+di,j+dj
            if (ii,jj) in idx: Am[p,idx[(ii,jj)]]+=1
            elif ii==-1:
                # ghost west: n=-x: du/dn=-ux ; Neumann: -ux=q ; Robin a u+b(-ux)=r
                if kind=='N':
                    q=-ux(0,y); # u_{-1}=u_{1}+2hq
                    Am[p,idx[(1,j)]]+=1; rhs[p]-=2*h*q
                else:
                    rr=a*ue(0,y)+b*(-ux(0,y)); # u_{-1}=u_1+(2h/b)(r-a u_0)
                    Am[p,idx[(1,j)]]+=1; Am[p,p]+=-2*h*a/b; rhs[p]-=2*h*rr/b
            else: rhs[p]-=ue(ii*h,jj*h)
        rhs[p]+=h*h*fe(x,y)
    u=sla.spsolve(Am.tocsr(),rhs); return max(abs(u[p]-ue(i*h,j*h)) for (i,j),p in idx.items())
for kind in 'NR':
    e=[solve(M,kind) for M in (10,20,40)]; print('Q417',kind,e,[e[0]/e[1],e[1]/e[2]])
# Q418/419/420/421 model problem
for N in (7,15,31):
    h=1/(N+1); Aa=(np.kron(np.eye(N),T(N))+np.kron(T(N),np.eye(N)))/h**2
    ev=np.linalg.eigvalsh(Aa); kap=ev.max()/ev.min()
    kapf=1/np.tan(np.pi/(2*(N+1)))**2
    D=np.diag(np.diag(Aa)); Lm=-np.tril(Aa,-1); U=-np.triu(Aa,1)
    BJ=np.linalg.solve(D,Lm+U); BG=np.linalg.solve(D-Lm,U); w=2/(1+np.sin(np.pi/(N+1)))
    BS=np.linalg.solve(D-w*Lm,(1-w)*D+w*U)
    rho=lambda M:max(abs(np.linalg.eigvals(M)))
    print('N',N,'kappa',kap,kapf,4/(np.pi*h)**2,'| rhoJ',rho(BJ),np.cos(np.pi/(N+1)),'rhoGS',rho(BG),np.cos(np.pi/(N+1))**2,'| SOR',rho(BS),w-1,(1-np.sin(np.pi/(N+1)))/(1+np.sin(np.pi/(N+1))),
          'sym',np.allclose(Aa,Aa.T),'minE',ev.min()>0,'nnz',np.count_nonzero(Aa))
    # diag dominance
    off=np.abs(Aa).sum(1)-np.abs(np.diag(Aa)); print('  diag dom: all >=',np.all(np.diag(Aa)>=off-1e-9),'strict rows',np.sum(np.diag(Aa)>off+1e-9),'of',N*N)
# omega scan
N=15;h=1/(N+1);Aa=(np.kron(np.eye(N),T(N))+np.kron(T(N),np.eye(N)))/h**2;D=np.diag(np.diag(Aa));Lm=-np.tril(Aa,-1);U=-np.triu(Aa,1)
best=min(((max(abs(np.linalg.eigvals(np.linalg.solve(D-w*Lm,(1-w)*D+w*U)))),w) for w in np.linspace(1.0,1.99,100)));print('scan best',best,'theory',2/(1+np.sin(np.pi/16)))
# iteration counts to 1e-6 reduction
for N in (15,31,63):
    c=np.cos(np.pi/(N+1)); s=np.sin(np.pi/(N+1)); print('iters',N,np.log(1e-6)/np.log(c),np.log(1e-6)/np.log(c*c),np.log(1e-6)/np.log((1-s)/(1+s)))
# Q408: condition number of CN matrix I-(dt/2)Lh in 2D
for N in (15,31):
    h=1/(N+1); Lh=-(np.kron(np.eye(N),T(N))+np.kron(T(N),np.eye(N)))/h**2
    for dt in (h,h*h):
        Am=np.eye(N*N)-dt/2*Lh; ev=np.linalg.eigvalsh(Am); print('Q408 N',N,'dt/h',dt/h,'kappa',ev.max()/ev.min(),'1+4dt/h2',1+4*dt/h**2)
