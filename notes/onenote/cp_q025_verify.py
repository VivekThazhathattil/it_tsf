import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sympy as s
np.set_printoptions(precision=5,suppress=True,linewidth=150)
def lap(N,h=None):
    T=sp.diags([-1,2,-1],[-1,0,1],shape=(N,N)); I=sp.identity(N)
    return (sp.kron(I,T)+sp.kron(T,I)).tocsr()   # h^2 * (-Laplacian)
# ---- Q422/423/424/427: iteration counts
def rbsor(N,w,b,tol=1e-6,maxit=200000):
    u=np.zeros((N+2,N+2)); I,J=np.meshgrid(np.arange(1,N+1),np.arange(1,N+1),indexing='ij')
    red=((I+J)%2==0); B=np.zeros_like(u); B[1:-1,1:-1]=b
    r0=np.linalg.norm(b); k=0
    while k<maxit:
        for m in (red,~red):
            avg=np.zeros_like(u); avg[1:-1,1:-1]=0.25*(u[2:,1:-1]+u[:-2,1:-1]+u[1:-1,2:]+u[1:-1,:-2]+b)
            u[1:-1,1:-1]=np.where(m,(1-w)*u[1:-1,1:-1]+w*avg[1:-1,1:-1],u[1:-1,1:-1])
        k+=1
        res=b-(4*u[1:-1,1:-1]-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])
        if np.linalg.norm(res)<tol*r0: return k
def jacobi(N,b,tol=1e-6):
    u=np.zeros((N+2,N+2)); r0=np.linalg.norm(b); k=0
    while True:
        u[1:-1,1:-1]=0.25*(u[2:,1:-1]+u[:-2,1:-1]+u[1:-1,2:]+u[1:-1,:-2]+b); k+=1
        res=b-(4*u[1:-1,1:-1]-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])
        if np.linalg.norm(res)<tol*r0: return k
def cg(A,b,tol=1e-6):
    x=np.zeros_like(b); r=b.copy(); p=r.copy(); rs=r@r; r0=np.sqrt(rs); k=0
    while np.sqrt(rs)>tol*r0:
        Ap=A@p; al=rs/(p@Ap); x+=al*p; r-=al*Ap; rn=r@r; p=r+rn/rs*p; rs=rn; k+=1
    return k
rng=np.random.default_rng(0)
print("N  rhoJ  rhoGS  rhoSORopt | iter Jacobi GS(RB) SORopt CG | kappa")
for N in (15,31,63):
    h=1/(N+1); b=rng.standard_normal((N,N)); A=lap(N)
    rJ=np.cos(np.pi*h); wopt=2/(1+np.sin(np.pi*h)); rS=wopt-1
    kap=1/np.tan(np.pi*h/2)**2
    print(N,rJ,rJ**2,rS,"|",jacobi(N,b),rbsor(N,1,b),rbsor(N,wopt,b),cg(A,b.ravel()),"|",kap,
      "pred",np.log(1e-6)/np.log(rJ),np.log(1e-6)/np.log(rJ**2),np.log(1e-6)/np.log(rS))
# Q427 dense spectral radii N=7: Jacobi, lex GS, RBGS, SOR
N=7; A=lap(N).toarray(); D=np.diag(np.diag(A)); L=-np.tril(A,-1); U=-np.triu(A,1)
rho=lambda M:max(abs(np.linalg.eigvals(M)))
BJ=np.linalg.solve(D,L+U); BGS=np.linalg.solve(D-L,U)
I,J=np.meshgrid(np.arange(N),np.arange(N),indexing='ij'); col=((I+J)%2).ravel(); perm=np.argsort(col,kind='stable'); Ap=A[np.ix_(perm,perm)]
Dp=np.diag(np.diag(Ap)); Lp=-np.tril(Ap,-1); Up=-np.triu(Ap,1); BRB=np.linalg.solve(Dp-Lp,Up)
print("Q427 N=7 rhoJ,rhoGS lex,rhoGS RB,cos^2",rho(BJ),rho(BGS),rho(BRB),np.cos(np.pi/8)**2)
nr=int((col==0).sum()); print("RB blocks: diag of red block is diagonal:",np.allclose(Ap[:nr,:nr],np.diag(np.diag(Ap[:nr,:nr]))))
w=2/(1+np.sin(np.pi/8)); Bw=np.linalg.solve(Dp-w*Lp,(1-w)*Dp+w*Up); Bw0=np.linalg.solve(D-w*L,(1-w)*D+w*U); print("SOR opt rho RB, lex, formula",rho(Bw),rho(Bw0),w-1)
# Q425 DMP
N=15; h=1/(N+1); A=lap(N)
f=-rng.random((N,N))   # f<=0
# with boundary data g: solve A u = h^2 f + boundary
x=np.linspace(0,1,N+2); X,Y=np.meshgrid(x,x,indexing='ij'); g=np.sin(3*X)*np.cos(2*Y)+X*Y
ub=g.copy(); ub[1:-1,1:-1]=0
bnd=np.zeros((N,N)); bnd[0,:]+=g[0,1:-1]; bnd[-1,:]+=g[-1,1:-1]; bnd[:,0]+=g[1:-1,0]; bnd[:,-1]+=g[1:-1,-1]
u=sla.spsolve(A.tocsc(),(h*h*f+bnd).ravel()).reshape(N,N)
bm=np.concatenate([g[0],g[-1],g[:,0],g[:,-1]]).max(); print("Q425 f<=0: max interior",u.max(),"max boundary",bm)
f2=-f; u2=sla.spsolve(A.tocsc(),(h*h*f2+bnd).ravel()).reshape(N,N); bmn=np.concatenate([g[0],g[-1],g[:,0],g[:,-1]]).min(); print(" f>=0 min interior",u2.min(),"min boundary",bmn)
fr=rng.standard_normal((N,N)); fr/=abs(fr).max(); u3=sla.spsolve(A.tocsc(),(h*h*fr).ravel()); print(" |u|<=||f||/8:",abs(u3).max(),1/8)
Ai=np.linalg.inv(lap(7).toarray()); print(" min of A^-1 entry (5pt,N=7):",Ai.min())
# 9-point compact matrix
def lap9(N):
    T1=sp.diags([-1,4,-1],[-1,0,1],shape=(N,N)); 
    S=sp.diags([-1,0,-1],[-1,0,1],shape=(N,N))  # neighbours
    # 9pt: 20 centre, -4 edges, -1 corners (times 1/6h^2)
    I=sp.identity(N); E=sp.diags([1,1],[-1,1],shape=(N,N))
    return (20*sp.identity(N*N)-4*(sp.kron(I,E)+sp.kron(E,I))-sp.kron(E,E)).tocsr()/6
A9=lap9(7).toarray(); print(" 9-pt: offdiag max",(A9-np.diag(np.diag(A9))).max(),"min inverse entry",np.linalg.inv(A9).min())
# Q426 convergence rates
def solve(N,mode):
    h=1/(N+1); x=np.linspace(0,1,N+2); X,Y=np.meshgrid(x,x,indexing='ij')
    ue=np.exp(X)*np.sin(np.pi*Y)+X**2*Y; f=-(np.exp(X)*np.sin(np.pi*Y)*(1-np.pi**2)+2*Y)   # -lap u = f
    f=-(np.exp(X)*np.sin(np.pi*Y)-np.pi**2*np.exp(X)*np.sin(np.pi*Y)+2*Y)
    lapf=-(np.exp(X)*np.sin(np.pi*Y)*(1-np.pi**2)*(1-np.pi**2))  # -lap(f_true)... compute below
    return h,x,X,Y,ue,f
def run(N,mode):
    h=1/(N+1); x=np.linspace(0,1,N+2); X,Y=np.meshgrid(x,x,indexing='ij')
    ue=np.exp(X)*np.sin(np.pi*Y)+X**2*Y
    F=lambda X,Y:-( (1-np.pi**2)*np.exp(X)*np.sin(np.pi*Y)+2*Y )   # f=-lap u
    # lap f: d2/dx2 + d2/dy2 of F
    lapF=lambda X,Y:-( (1-np.pi**2)**2*np.exp(X)*np.sin(np.pi*Y)*1 )  # exp(X)sin: (1-pi^2)*(1-pi^2) ; 2Y term has lap 0
    fi=F(X,Y)[1:-1,1:-1]
    if mode=='5': Aop=lap(N); rhs=h*h*fi
    else:
        Aop=lap9(N)*6/6; rhs=h*h*fi.copy()
        if mode=='9c': rhs=h*h*(fi - h*h/12*lapF(X,Y)[1:-1,1:-1]*(-1)*(-1))  # placeholder fixed below
    return h,x,X,Y,ue,fi,Aop,rhs
# explicit clean version
def err(N,mode):
    h=1/(N+1); x=np.linspace(0,1,N+2); X,Y=np.meshgrid(x,x,indexing='ij')
    ue=np.exp(X)*np.sin(np.pi*Y)+X**2*Y
    fe=-((1-np.pi**2)*np.exp(X)*np.sin(np.pi*Y)+2*Y)        # -lap u
    lapfe=-((1-np.pi**2)**2*np.exp(X)*np.sin(np.pi*Y))      # lap of fe (fe = -(..)exp.. -2Y)
    # -lap_h9 u = fe + h^2/12 * (-lap fe)... derive: lap_h9 u = lap u + h^2/12 lap^2 u ; lap u=-fe, lap^2 u=-lap fe
    # so (-lap_h9) u = fe + h^2/12 lap fe
    ub=ue.copy(); ub[1:-1,1:-1]=0
    def bc(M):
        b=np.zeros((N,N)); b[0,:]+=M[0,1:-1]; b[-1,:]+=M[-1,1:-1]; b[:,0]+=M[1:-1,0]; b[:,-1]+=M[1:-1,-1]; return b
    if mode=='5':
        A=lap(N); rhs=h*h*fe[1:-1,1:-1]+bc(ue)
    else:
        A=lap9(N); I=sp.identity(N); E=sp.diags([1,1],[-1,1],shape=(N,N))
        bnd=4*bc(ue)  # edge neighbours
        # corner neighbours of boundary-adjacent nodes: use full padded array
        P=ue.copy(); P[1:-1,1:-1]=0
        corners=np.zeros((N,N))
        for di in (-1,1):
            for dj in (-1,1):
                corners+=P[1+di:N+1+di,1+dj:N+1+dj]
        edges=P[2:,1:-1]+P[:-2,1:-1]+P[1:-1,2:]+P[1:-1,:-2]
        rhsf=fe[1:-1,1:-1]+(h*h/12*lapfe[1:-1,1:-1] if mode=='9c' else 0)
        rhs=h*h*rhsf+(4*edges+corners)/6
    u=sla.spsolve(A.tocsc(),rhs.ravel()).reshape(N,N)
    return abs(u-ue[1:-1,1:-1]).max()
for mode in ('5','9','9c'):
    e=[err(N,mode) for N in (7,15,31,63)]; print("Q426 mode",mode,e,"rates",[np.log2(e[i]/e[i+1]) for i in range(3)])
# symbols at kh=1 along axis and diagonal
for ang in (0,np.pi/4):
    kx,ky=np.cos(ang),np.sin(ang)
    L5=2*(np.cos(kx)+np.cos(ky)-2); L9=(8*np.cos(kx)+8*np.cos(ky)+4*np.cos(kx)*np.cos(ky)-20)/6*1
    # compact 9pt symbol: (4(cx+cy)*2 ... ) recompute properly
    cx,cy=np.cos(kx),np.cos(ky); L9=(8*cx+8*cy+4*cx*cy-20)/6*1
    print("angle",ang,"L5/(-1)",L5,"L9",L9,"(exact -1, kh=1)")
# ---- hyperbolic schemes
lam,th=s.symbols('lambda theta',positive=True)
xi_up=1-lam*(1-s.exp(-s.I*th)); xi_lf=s.cos(th)-s.I*lam*s.sin(th); xi_lw=1-lam**2*(1-s.cos(th))-s.I*lam*s.sin(th)
for nm,xi in (('up',xi_up),('LF',xi_lf),('LW',xi_lw)):
    mod=s.simplify(s.expand_complex(xi*s.conjugate(xi))); print(nm,"|xi|^2 =",s.factor(s.simplify(mod)))
    ser=s.series(s.log(xi),th,0,5).removeO()   # ln xi = -i omega dt ; ln xi/dt with dt=lam dx/a => -i a k - c2 k^2 - i c3 k^3 ; theta=k dx
    c=s.expand(ser)
    t2=s.simplify(c.coeff(th,2)); t3=s.simplify(c.coeff(th,3))
    # c2 = -coeff(theta^2)*dx^2/dt/dx^2... in units a=1,dx=1: dt=lam: c2=-t2/lam ; c3 = i*t3/lam
    print("  c2 (nu_num, a=dx=1):",s.factor(s.simplify(-t2/lam)),"  c3 (u_xxx coeff):",s.factor(s.simplify(s.I*t3/lam)))
# numerical values table lam=0.5
def facs(l,t):
    return {'up':1-l*(1-np.exp(-1j*t)),'LF':np.cos(t)-1j*l*np.sin(t),'LW':1-l**2*(1-np.cos(t))-1j*l*np.sin(t)}
for l in (0.5,0.8):
  for t in (np.pi/4,np.pi/2,np.pi):
    print("lam",l,"theta/pi",t/np.pi,{k:(round(abs(v),4),round(-np.angle(v)/(l*t),4)) for k,v in facs(l,t).items()})
# Experiments advection periodic
def adv(N,l,nper,u0,scheme):
    x=np.arange(N)/N; u=u0(x); nst=int(round(nper*N/l)); l=nper*N/nst  # adjust lam to hit exactly
    for n in range(nst):
        um=np.roll(u,1); up=np.roll(u,-1)
        if scheme=='up': u=u-l*(u-um)
        elif scheme=='LF': u=0.5*(up+um)-0.5*l*(up-um)
        elif scheme=='LW': u=u-0.5*l*(up-um)+0.5*l*l*(up-2*u+um)
        elif scheme=='FTCS': u=u-0.5*l*(up-um)
        elif scheme=='mm':
            d=up-u; r=np.where(d!=0,(u-um)/np.where(d==0,1,d),0); ph=np.maximum(0,np.minimum(1,r))
            F=u+0.5*(1-l)*ph*d; u=u-l*(F-np.roll(F,1))
    return x,u
sm=lambda x:np.sin(2*np.pi*x)
print("Q430/435 smooth error L_inf, lam~0.8, one period")
for sch in ('up','LF','LW'):
    e=[abs(adv(N,0.8,1,sm,sch)[1]-sm(adv(N,0.8,1,sm,sch)[0])).max() for N in (50,100,200,400)]; print(sch,e,"rates",[round(np.log2(e[i]/e[i+1]),2) for i in range(3)])
e=[abs(adv(N,0.8,1,sm,'FTCS')[1]-sm(adv(N,0.8,1,sm,'FTCS')[0])).max() for N in (50,100,200)]; print("FTCS",e)
sq=lambda x:((x>0.25)&(x<0.5)).astype(float)
gs=lambda x:np.exp(-((x-0.5)/0.08)**2)
print("Q437/441/442 N=200 lam=0.8 one period (L2 err, min, max, TV)")
for nm,u0 in (('square',sq),('gauss',gs)):
  for sch in ('up','LF','LW','mm'):
    x,u=adv(200,0.8,1,u0,sch); ex=u0(x); tv=abs(np.diff(np.append(u,u[0]))).sum()
    print(nm,sch,"L2",np.sqrt(np.mean((u-ex)**2)),"min",u.min(),"max",u.max(),"TV",tv,"TV0",abs(np.diff(np.append(ex,ex[0]))).sum())
# LW coefficients sign
l=0.8; print("LW coeffs",l*(1+l)/2,1-l*l,-l*(1-l)/2)
# Q436 Burgers Rusanov vs nonconservative
N=200; dx=1/N; x=(np.arange(N)+.5)*dx; u0=np.where(x<0.25,1.0,0.0); dt=0.5*dx; T=0.4
def run_b(kind):
    u=u0.copy(); t=0
    while t<T-1e-12:
        d=min(dt,T-t)
        if kind=='cons':
            up=np.append(u[1:],u[-1]); f=0.5*u**2; fp=0.5*up**2; a=np.maximum(abs(u),abs(up)); F=0.5*(f+fp)-0.5*a*(up-u)
            Fm=np.insert(F[:-1],0,0.5*u[0]**2)  # inflow flux f(u_L)
            u=u-d/dx*(F-Fm)
        else:
            um=np.insert(u[:-1],0,u[0]); u=u-d/dx*u*(u-um)
        t+=d
    return u
for kind in ('cons','nonc'):
    u=run_b(kind); i=np.argmax(u<0.5); print("Burgers",kind,"shock position (u=.5 crossing)",x[i],"expected",0.25+0.5*T)
# Q440
print("Q440 2D donor-cell upwind: |xi| at theta=(pi,pi) =",lambda_:=None)
def up2d(sumc,steps=300):
    N=64; h=1.0; l=sumc/2; rng=np.random.default_rng(1); u=rng.standard_normal((N,N))*1e-3
    for k in range(steps): u=u-l*(u-np.roll(u,1,0))-l*(u-np.roll(u,1,1))
    return abs(u).max()
print(" sum=0.98:",up2d(0.98)," sum=1.1:",up2d(1.1))
def wave2d(cfl,steps=400):
    N=64; rng=np.random.default_rng(2); u0=rng.standard_normal((N,N))*1e-3; u1=u0.copy(); r=cfl**2
    for k in range(steps):
        lapu=np.roll(u1,1,0)+np.roll(u1,-1,0)+np.roll(u1,1,1)+np.roll(u1,-1,1)-4*u1
        u0,u1=u1,2*u1-u0+r*lapu
    return abs(u1).max()
print(" 2D wave c dt/h=0.70:",wave2d(0.70)," 0.72:",wave2d(0.72)," 1.5D check 1/sqrt2=",1/np.sqrt(2))
print(" Euler dt for dx=1mm,u=100,c=340:",1e-3/440)
# Q443 ghost point
al=1.0; kk=3.0
def heat(N,T=0.05):
    L=1.0; dx=L/N; x=np.arange(N+1)*dx; r=0.25; dt=r*dx*dx/al; n=int(round(T/dt)); dt=T/n; r=al*dt/dx**2
    ex=lambda x,t:np.exp(-al*kk**2*t)*np.sin(kk*x)+0.5*x*0+np.exp(-al*kk**2*t)*np.cos(kk*x-0.7)*0
    # exact: u=e^{-a k^2 t} cos(k x + phi)+ ... use u=e^{-al k^2 t} sin(k x + 0.5): u_x(0)=k e^{..} cos(.5)
    ph=0.5; ex=lambda x,t:np.exp(-al*kk**2*t)*np.sin(kk*x+ph)
    g=lambda t:kk*np.exp(-al*kk**2*t)*np.cos(ph)
    u=ex(x,0); 
    for m in range(n):
        t=m*dt; un=u.copy()
        un[1:-1]=u[1:-1]+r*(u[2:]-2*u[1:-1]+u[:-2])
        un[0]=(1-2*r)*u[0]+2*r*u[1]-2*r*dx*g(t)
        un[-1]=ex(1.0,(m+1)*dt)
        u=un
    return abs(u-ex(x,T)).max()
e=[heat(N) for N in (10,20,40,80)]; print("Q443 ghost-point errors",e,"rates",[round(np.log2(e[i]/e[i+1]),2) for i in range(3)])
# first-order boundary (u1-u0)/dx = g: compare
def heat1(N,T=0.05):
    L=1.0; dx=L/N; x=np.arange(N+1)*dx; r=0.25; dt=r*dx*dx/al; n=int(round(T/dt)); dt=T/n; r=al*dt/dx**2
    ph=0.5; ex=lambda x,t:np.exp(-al*kk**2*t)*np.sin(kk*x+ph); g=lambda t:kk*np.exp(-al*kk**2*t)*np.cos(ph)
    u=ex(x,0)
    for m in range(n):
        un=u.copy(); un[1:-1]=u[1:-1]+r*(u[2:]-2*u[1:-1]+u[:-2]); un[-1]=ex(1.0,(m+1)*dt); un[0]=un[1]-dx*g((m+1)*dt); u=un
    return abs(u-ex(x,T)).max()
e=[heat1(N) for N in (10,20,40,80)]; print("Q443 first-order BC errors",e,"rates",[round(np.log2(e[i]/e[i+1]),2) for i in range(3)])
# Q444 check
def stencil(offs,d):
    A=s.Matrix([[s.Rational(o)**k for o in offs] for k in range(len(offs))]); b=s.Matrix([s.factorial(d) if k==d else 0 for k in range(len(offs))]); return A.LUsolve(b).T
print(stencil([0,1,2],1),stencil([0,1,2,3],2))
# ---- part 2: multigrid V(2,2) contraction and smoothing factors (LFA by brute force on periodic grid)
def mg_vcycle(u,b,N,nu=2):
    h2=(1/(N+1))**2
    def rb(u,b,k):
        I,J=np.meshgrid(np.arange(1,N+1),np.arange(1,N+1),indexing='ij'); red=((I+J)%2==0)
        for _ in range(k):
            for m in (red,~red):
                avg=0.25*(u[2:,1:-1]+u[:-2,1:-1]+u[1:-1,2:]+u[1:-1,:-2]+h2*b)
                u[1:-1,1:-1]=np.where(m,avg,u[1:-1,1:-1])
        return u
    if N<=3:
        A=lap(N)/h2; u[1:-1,1:-1]=np.linalg.solve(A.toarray(),b.ravel()).reshape(N,N); return u
    u=rb(u,b,nu)
    r=b-(4*u[1:-1,1:-1]-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])/h2
    Nc=(N-1)//2; rp=np.zeros((N+2,N+2)); rp[1:-1,1:-1]=r
    rc=np.zeros((Nc,Nc))
    for i in range(Nc):
        for j in range(Nc):
            I,J=2*i+2,2*j+2
            rc[i,j]=(4*rp[I,J]+2*(rp[I+1,J]+rp[I-1,J]+rp[I,J+1]+rp[I,J-1])+rp[I+1,J+1]+rp[I+1,J-1]+rp[I-1,J+1]+rp[I-1,J-1])/16
    ec=np.zeros((Nc+2,Nc+2)); ec=mg_vcycle(ec,rc,Nc,nu)
    e=np.zeros((N+2,N+2))
    for i in range(Nc+2):
        for j in range(Nc+2):
            e[2*i,2*j]=ec[i,j]
    for i in range(0,N+2,2):
        for j in range(1,N+2,2): e[i,j]=0.5*(e[i,j-1]+e[i,j+1])
    for i in range(1,N+2,2):
        for j in range(0,N+2):
            e[i,j]=0.5*(e[i-1,j]+e[i+1,j])
    u=u+e; u=rb(u,b,nu); return u
for N in (15,31,63):
    rng=np.random.default_rng(3); b=rng.standard_normal((N,N)); u=np.zeros((N+2,N+2)); h2=(1/(N+1))**2; rs=[]
    for k in range(8):
        u=mg_vcycle(u,b,N); r=b-(4*u[1:-1,1:-1]-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])/h2; rs.append(np.linalg.norm(r))
    print("MG V(2,2) N",N,"residual factors",np.round(np.array(rs[1:])/np.array(rs[:-1]),3),"cycles for 1e-6:",np.searchsorted(-np.array(rs),-1e-6*np.linalg.norm(b)) )
# smoothing factors by LFA on periodic grid n=32
n=32; idx=lambda i,j:(i%n)*n+(j%n)
def sweepop(kind):
    S=np.eye(n*n)
    def apply(u,pts,w=1.0):
        for (i,j) in pts: u[idx(i,j)]=0.25*(u[idx(i+1,j)]+u[idx(i-1,j)]+u[idx(i,j+1)]+u[idx(i,j-1)])
    cols=[]
    for c in range(n*n):
        u=np.zeros(n*n); u[c]=1
        if kind=='lex': apply(u,[(i,j) for i in range(n) for j in range(n)])
        elif kind=='rb': apply(u,[(i,j) for i in range(n) for j in range(n) if (i+j)%2==0]); apply(u,[(i,j) for i in range(n) for j in range(n) if (i+j)%2==1])
        elif kind=='jac':
            v=u.copy(); apply(v,[(i,j) for i in range(n) for j in range(n)]) if False else None
            w=0.8; un=u.copy()
            for i in range(n):
                for j in range(n): un[idx(i,j)]=(1-w)*u[idx(i,j)]+w*0.25*(u[idx(i+1,j)]+u[idx(i-1,j)]+u[idx(i,j+1)]+u[idx(i,j-1)])
            u=un
        cols.append(u)
    return np.array(cols).T
F=np.fft.fft(np.eye(n),axis=0)/np.sqrt(n); F2=np.kron(F,F); k=np.fft.fftfreq(n)*2*np.pi
K1,K2=np.meshgrid(k,k,indexing='ij'); high=(np.maximum(abs(K1),abs(K2))>=np.pi/2).ravel()
P=np.diag(high.astype(float))
for kind in ('lex','rb','jac'):
    S=sweepop(kind); Sf=F2.conj().T@S@F2; M=P@Sf@P
    print("LFA smoothing factor",kind,max(abs(np.linalg.eigvals(M[np.ix_(high,high)]))))
