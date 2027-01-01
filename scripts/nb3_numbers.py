# numbers quoted in notes/onenote/nb3.tex (all computed here)
import numpy as np, math, time
from scipy import stats, special, integrate
rng=np.random.default_rng(1)
print("== BC: Gaussian iid exceedance counts")
N=10**6; x=rng.standard_normal(N); n=np.arange(1,N+1); 
for c in (1.2,1.5,2.0):
    thr=c*np.sqrt(np.log(n+1)); cnt=(np.abs(x)>thr); print(c, 'sum P approx', np.sum(2*stats.norm.sf(thr)), 'count', cnt.sum(), 'last idx', n[cnt][-1] if cnt.any() else None)
print("== SLLN 4th-moment bound")
nn=100; mu4=1/16; s2=.25; E4=nn*mu4+3*nn*(nn-1)*s2**2; print('E S4',E4,'bound',E4/(nn**4*.1**4), 'cheb',s2/(nn*.01),'exact', 2*stats.binom.sf(60,100,.5))
print("== Hoelder coupling"); print(math.sqrt(2)*math.sqrt(1/3), 0.75, 0.5)
print("== Pareto 1.5 mean", 1.5/(0.5))
print("== Taylor 1/(1+x^2)")
for xx in (0.5,1.5):
    print(xx,[sum((-1)**k*xx**(2*k) for k in range(m+1)) for m in (2,5,10,20)], 1/(1+xx**2))
print('exp(-1/x^2) at 0.5',math.exp(-4))
print("== cond indep"); p=np.array([[.41,.09],[.09,.41]]); px=p.sum(1); I=sum(p[i,j]*np.log2(p[i,j]/px[i]/px[j]) for i in range(2) for j in range(2)); print('I',I)
print("== sigma alg sum"); print(0)
print("== continuum"); kB=1.380649e-23;T=293;pp=101325;d=3.7e-10; lam=kB*T/(math.sqrt(2)*math.pi*d*d*pp); nd=pp/(kB*T); print('lambda',lam,'n',nd,'N in 1um^3',nd*1e-18,'1/sqrtN',1/math.sqrt(nd*1e-18), 'N in (10nm)^3', nd*1e-24)
print("== student t")
for nu in (1,2,3,5,10,30): print(nu, stats.t.ppf(.975,nu), stats.t.sf(4,nu)*2, 'var', (nu/(nu-2) if nu>2 else np.inf))
print('z-interval n=5 coverage', 2*stats.t.cdf(1.96,4)-1, 'n=10', 2*stats.t.cdf(1.96,9)-1,'n=30',2*stats.t.cdf(1.96,29)-1)
M=200000
for nsm in (5,):
    X=rng.standard_normal((M,nsm)); m=X.mean(1); s=X.std(1,ddof=1); 
    print('sim z',np.mean(np.abs(m)<1.96*s/np.sqrt(nsm)),'t',np.mean(np.abs(m)<stats.t.ppf(.975,nsm-1)*s/np.sqrt(nsm)))
print("== hot wire CI"); Neff=60/(2*0.01); print(Neff, 1.96*0.5/np.sqrt(Neff), 1.96*0.5/np.sqrt(6000))
print("== MI bivariate t")
def Ibt(nu,rho):
    g=special.gammaln; ps=special.digamma
    return -0.5*np.log(1-rho**2)+g(nu/2)+g((nu+2)/2)-2*g((nu+1)/2)+(nu+1)*(ps((nu+1)/2)-ps(nu/2))-(nu+2)/nu
def mc(nu,rho,M=2_000_000):
    L=np.linalg.cholesky([[1,rho],[rho,1]]); Z=(rng.standard_normal((M,2))@L.T); V=rng.chisquare(nu,M); X=Z/np.sqrt(V/nu)[:,None]
    x,y=X[:,0],X[:,1]; q=(x*x-2*rho*x*y+y*y)/(1-rho**2)
    lf=special.gammaln((nu+2)/2)-special.gammaln(nu/2)-np.log(nu*np.pi)-0.5*np.log(1-rho**2)-(nu+2)/2*np.log1p(q/nu)
    l1=lambda t: special.gammaln((nu+1)/2)-special.gammaln(nu/2)-0.5*np.log(nu*np.pi)-(nu+1)/2*np.log1p(t*t/nu)
    return np.mean(lf-l1(x)-l1(y))
for nu,rho in ((3,0),(3,0.5),(10,0.5),(1,0.5),(30,0.5),(3,0.9)):
    print(nu,rho,'formula',Ibt(nu,rho),'MC',mc(nu,rho),'gauss',-0.5*np.log(1-rho**2))
print("== Cauchy truncated variance")
for L in (10,100,1000): print(L, 2/np.pi*(L-np.arctan(L)))
c=rng.standard_cauchy(10**6)
print('running std', [np.std(c[:k]) for k in (100,10**3,10**4,10**5,10**6)])
print('mean n=1 vs n=1000 IQR', stats.iqr(rng.standard_cauchy(20000)), stats.iqr(rng.standard_cauchy((20000,1000)).mean(1)))
print("== tail crossing t3 unit var vs gaussian")
nu=3; sc=np.sqrt((nu-2)/nu)
f=lambda x: stats.t.pdf(x/sc,nu)/sc-stats.norm.pdf(x)
xs=np.linspace(0.5,6,5000); sg=np.sign(f(xs)); print('crossings', xs[1:][sg[1:]!=sg[:-1]])
print('P(|X|>3) gauss',2*stats.norm.sf(3),'t3',2*stats.t.sf(3/sc,nu), 'P(|X|>5)',2*stats.norm.sf(5),2*stats.t.sf(5/sc,nu))
print('95pct gauss',stats.norm.ppf(.975),'t3 unitvar',stats.t.ppf(.975,3)*sc)
print("== QQ t3 sample"); s=stats.t.rvs(3,size=1000,random_state=2); s=s/s.std(); print(np.sort(s)[[0,-1]], stats.norm.ppf([1/2000,1-1/2000]), stats.kurtosis(s,fisher=False))
print("== pareto"); 
for a in (1.5,3,5):
    xp=(1-rng.random(10**6))**(-1/a); print('alpha',a,'mean',xp.mean(),'theory', a/(a-1), 'max/sum of x^2', (xp**2).max()/ (xp**2).sum(), 'var est',xp.var(), 'theory', (a/((a-2)*(a-1)**2) if a>2 else np.inf))
print('p-th moment of unit gaussian', [2**(p/2)*special.gamma((p+1)/2)/np.sqrt(np.pi) for p in (1,2,4,6,8)])
print("== survival: 3-sigma"); print(stats.norm.sf(3), stats.expon.sf(3), (3**-1.5))
print("== CK"); P=np.array([[0.95,0.05],[0.2,0.8]]); print(P@P, np.linalg.matrix_power(P,3), np.linalg.matrix_power(P,50)[0], np.linalg.eig(P.T)[0])
w,v=np.linalg.eig(P.T); pi=v[:,np.argmax(w)].real; print(pi/pi.sum())
print("== ergodic AR1")
phi=.9; ntot=2000; R=2000
est={'mean':[], 'var':[], 'm4':[]}
for r in range(R):
    e=rng.standard_normal(ntot); x=np.empty(ntot); x[0]=e[0]/np.sqrt(1-phi**2)
    for t in range(1,ntot): x[t]=phi*x[t-1]+e[t]
    est['mean'].append(x.mean()); est['var'].append(x.var()); est['m4'].append((x**4).mean())
s2=1/(1-phi**2)
print('rel std mean(abs wrt sd)', np.std(est['mean'])/np.sqrt(s2), 'var rel', np.std(est['var'])/s2, 'm4 rel', np.std(est['m4'])/(3*s2**2))
print('Neff mean', ntot*(1-phi)/(1+phi), 'pred sd mean', 1/np.sqrt(ntot*(1-phi)/(1+phi)), 'Neff var', ntot*(1-phi**2)/(1+phi**2), 'pred sqrt(2/Neff)', np.sqrt(2/(ntot*(1-phi**2)/(1+phi**2))))
print("== oscillator"); m=.1;k=10;E=.5; print(np.sqrt(2*E/k), np.sqrt(2*m*E), math.pi*np.sqrt(2*E/k)*np.sqrt(2*m*E), 2*math.pi*E/np.sqrt(k/m))
print("== Lorenz")
def lor(s,t=0,sg=10,r=28,b=8/3): return np.array([sg*(s[1]-s[0]), s[0]*(r-s[2])-s[1], s[0]*s[1]-b*s[2]])
from scipy.integrate import solve_ivp
def jac(s,sg=10,r=28,b=8/3): return np.array([[-sg,sg,0],[r-s[2],-1,-s[0]],[s[1],s[0],-b]])
def rhs(t,y):
    s=y[:3]; Q=y[3:].reshape(3,3); J=jac(s); return np.concatenate([lor(s),(J@Q).ravel()])
y=np.concatenate([[1,1,20],np.eye(3).ravel()]); lam=np.zeros(3); T=0; dt=0.5
sol=solve_ivp(rhs,[0,20],y,rtol=1e-9,atol=1e-9); y=sol.y[:,-1]
for i in range(2000):
    s=y[:3]; Q=y[3:].reshape(3,3); sol=solve_ivp(rhs,[0,dt],np.concatenate([s,Q.ravel()]),rtol=1e-9,atol=1e-9); y=sol.y[:,-1]
    Q=y[3:].reshape(3,3); Qq,Rr=np.linalg.qr(Q); lam+=np.log(np.abs(np.diag(Rr))); y[3:]=Qq.ravel()
lam/=2000*dt; print('Lyap',lam,'sum',lam.sum(),'KY',2+lam[0]/abs(lam[2]),'div',-(10+1+8/3), 'shrink 1 time unit',np.exp(-(10+1+8/3)))
# separation time
sol=solve_ivp(lambda t,s: lor(s),[0,30],[1,1,20],rtol=1e-12,atol=1e-12,dense_output=True)
s0=sol.sol(30); a=solve_ivp(lambda t,s: lor(s),[0,40],s0,rtol=1e-12,atol=1e-12,dense_output=True); b=solve_ivp(lambda t,s: lor(s),[0,40],s0+np.array([1e-8,0,0]),rtol=1e-12,atol=1e-12,dense_output=True)
tt=np.linspace(0,40,401); d=np.linalg.norm(a.sol(tt)-b.sol(tt),axis=0); print('sep 1e-8 ->', [ (t,dd) for t,dd in zip(tt[::40],d[::40])]); print('t to reach 1:', tt[np.argmax(d>1)], 'pred', np.log(1e8)/lam[0])
print("== standard map")
def smap(x,p,K=2.0,n=60):
    out=[]
    for i in range(n):
        p=(p+K*np.sin(x)); x=(x+p)%(2*np.pi); p=p%(2*np.pi); out.append((x,p))
    return out
def smap2(x,p,K,n):
    for i in range(n): p=p+K*np.sin(x); x=(x+p)%(2*np.pi)
    return x,p
for n in (0,10,20,40):
    a=smap2(1.0,2.0,2.0,n); b=smap2(1.0,2.0+1e-8,2.0,n); print(n, abs(a[0]-b[0]) if True else 0, abs(a[1]-b[1]))
print("== baker dissipative"); a=1/3; print(1+np.log(2)/np.log(1/a))
print("== binomial measure p=.7")
p=.7; q=np.arange(-5,6)
tau=lambda q: -np.log2(p**q+(1-p)**q)
print('D0',tau(0)/(0-1)*(-1) if False else 1,'D1',-(p*np.log2(p)+(1-p)*np.log2(1-p)),'D2',-np.log2(p**2+(1-p)**2),'alpha min max',-np.log2(p),-np.log2(1-p))
lev=14; meas=np.array([1.0]);
for i in range(lev): meas=np.concatenate([meas*p,meas*(1-p)]) if False else np.stack([meas*p,meas*(1-p)],1).ravel()
for qq in (0,2,3):
    for l in (8,10,12,14):
        mm=meas.reshape(2**l,-1).sum(1); 
        print(qq,l, np.log2(np.sum(mm[mm>0]**qq)) if qq!=1 else None, end=' | ')
    print()
print("== sierpinski")
def chaos(n=400000):
    v=np.array([[0,0],[1,0],[.5,np.sqrt(3)/2]]); pt=np.array([.3,.3]); out=np.empty((n,2))
    for i in range(n): pt=(pt+v[rng.integers(3)])/2; out[i]=pt
    return out
pts=chaos()[100:]
cnts=[]
for k in range(2,9):
    eps=2.0**-k; ij=np.unique(np.floor(pts/eps).astype(int),axis=0); cnts.append(len(ij))
print(cnts, np.polyfit(np.log(2.0**np.arange(2,9)),np.log(cnts),1), math.log(3)/math.log(2))
print('pascal mod 2', all(((math.comb(n,k)%2==1)==((k&(n-k))==0)) for n in range(200) for k in range(n+1)))
print("== fBm")
H=0.3; n=2048; t=np.arange(1,n+1)/n
cov=0.5*(t[:,None]**(2*H)+t[None,:]**(2*H)-np.abs(t[:,None]-t[None,:])**(2*H)); Lc=np.linalg.cholesky(cov+1e-12*np.eye(n)); B=Lc@rng.standard_normal(n)
lags=np.array([1,2,4,8,16,32,64]); v=[np.mean((B[l:]-B[:-l])**2) for l in lags]; sl=np.polyfit(np.log(lags/n),np.log(v),1)[0]; print('H est',sl/2,'D=2-H',2-sl/2)
print("== dist corr")
def dcor(x,y):
    a=np.abs(x[:,None]-x[None,:]); b=np.abs(y[:,None]-y[None,:])
    A=a-a.mean(0)-a.mean(1)[:,None]+a.mean(); B=b-b.mean(0)-b.mean(1)[:,None]+b.mean()
    return np.sqrt((A*B).mean()/np.sqrt((A*A).mean()*(B*B).mean()))
x=rng.standard_normal(2000); y=x**2; print('pearson',np.corrcoef(x,y)[0,1],'dcor',dcor(x,y)); y2=np.sin(3*x)+0.0*x; print('pearson sin',np.corrcoef(x,y2)[0,1],'dcor',dcor(x,y2))
def mihist(x,y,b=20):
    h,_,_=np.histogram2d(x,y,b); p=h/h.sum(); px=p.sum(1,keepdims=True); py=p.sum(0,keepdims=True); m=p>0; return (p[m]*np.log2(p[m]/(px@py)[m])).sum()
xx=rng.standard_normal(200000); print('MI hist x,x^2', mihist(xx,xx**2,30), 'indep', mihist(xx,rng.standard_normal(200000),30))
print("== TE speed")
def te_naive(x,y,k=2):
    N=len(x); c={}
    for t in range(N-1):
        key=(x[t+1],x[t],y[t]); c[key]=c.get(key,0)+1
    tot=N-1; cx={};cxy={};cxx={}
    for (a,b,cc),v in c.items(): cxy[(b,cc)]=cxy.get((b,cc),0)+v; cxx[(a,b)]=cxx.get((a,b),0)+v; cx[b]=cx.get(b,0)+v
    return sum(v/tot*np.log2(v*cx[b]/(cxy[(b,cc)]*cxx[(a,b)])) for (a,b,cc),v in c.items())
def te_vec(x,y,L=4):
    idx=(x[1:]*L+x[:-1])*L+y[:-1]; c=np.bincount(idx,minlength=L**3).reshape(L,L,L).astype(float)  # [a,b,c]
    tot=c.sum(); pxy=c.sum(0,keepdims=True); pxx=c.sum(2,keepdims=True); px=c.sum((0,2),keepdims=True)
    with np.errstate(divide='ignore',invalid='ignore'): t=c/tot*np.log2(c*px/(pxy*pxx))
    return np.nansum(t)
N=10**6; y=rng.integers(0,4,N); x=np.zeros(N,dtype=int)
for t in range(N-1): x[t+1]= y[t] if rng.random()<0.6 else rng.integers(0,4)
t0=time.time(); a=te_naive(x,y); t1=time.time(); b=te_vec(x,y); t2=time.time(); print('TE naive',a,t1-t0,'vec',b,t2-t1)
print("== lift-up toy")
for R in (10,100,1000):
    A=np.array([[-1,0],[R,-2]],float); G=max(np.linalg.norm(__import__('scipy.linalg').linalg.expm(A*t),2)**2 for t in np.linspace(0,6,601)); print(R,G)
print("== K41 numbers"); eps=1;nu=1.5e-5; eta=(nu**3/eps)**.25; print(eta,(nu/eps)**.5,(nu*eps)**.25)
print('mix flat F=3exp(4 s^2)',[3*math.exp(4*s*s) for s in (0,.3,.5)])
