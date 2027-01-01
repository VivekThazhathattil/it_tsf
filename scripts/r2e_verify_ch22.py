"""Verification numbers for notes/onenote/r2e.tex, chapter 22 (round 2, batch e)."""
import numpy as np, math
from scipy import stats, special, optimize
from scipy.stats import qmc
rng=np.random.default_rng(22)
print('--1 ANOVA')
g=[rng.normal(m,1.0,10) for m in (2.0,2.4,3.1)]
np.set_printoptions(precision=4,suppress=True)
allx=np.concatenate(g); gm=allx.mean(); SSB=sum(len(x)*(x.mean()-gm)**2 for x in g); SSW=sum(((x-x.mean())**2).sum() for x in g)
k=3;N=30; F=(SSB/(k-1))/(SSW/(N-k)); print('means',[x.mean() for x in g],'SSB',SSB,'SSW',SSW,'F',F,'p',stats.f.sf(F,k-1,N-k),'scipy',stats.f_oneway(*g),'eta2',SSB/(SSB+SSW))
print('pairwise t p-values',[stats.ttest_ind(g[i],g[j]).pvalue for i,j in ((0,1),(0,2),(1,2))])
print('--2 contingency')
T=np.array([[30,10,10],[20,25,25]]); chi,p,dof,E=stats.chi2_contingency(T,correction=False); print(chi,p,dof,E); print('cramerV',math.sqrt(chi/(T.sum()*(min(T.shape)-1))))
T2=np.array([[8,2],[3,7]]); print('fisher',stats.fisher_exact(T2),'chi2 nocorr',stats.chi2_contingency(T2,correction=False)[:2],'yates',stats.chi2_contingency(T2)[:2],'E',stats.chi2_contingency(T2)[3])
print('--3 extreme value')
n=365; B=200000; mx=np.log(n)  # exponential max: Gumbel loc ln n scale 1
maxima=rng.exponential(1,(20000,n)).max(1); print('mean max',maxima.mean(),'ln n+gamma',math.log(n)+0.5772,'sd',maxima.std(),'pi/sqrt6',math.pi/math.sqrt(6))
for T in (10,100,1000): print('T',T,'level',math.log(n)-math.log(-math.log(1-1/T)),'exact exp quantile', -math.log(1-(1-1/T)**(1/n)) )
# 50-year sample, fit Gumbel and GEV, bootstrap
x50=rng.exponential(1,(50,n)).max(1)
loc,sc=stats.gumbel_r.fit(x50); print('gumbel fit',loc,sc,'100y',loc-sc*math.log(-math.log(0.99)))
c,l,s=stats.genextreme.fit(x50); print('gev c',c,l,s,'100y',stats.genextreme.isf(0.01,c,l,s))
bs=[];bsg=[]
for _ in range(1000):
    xb=rng.choice(x50,50); a,b=stats.gumbel_r.fit(xb); bs.append(a-b*math.log(-math.log(0.99)))
print('gumbel boot CI 100y',np.percentile(bs,[2.5,50,97.5]),'true',math.log(n)-math.log(-math.log(0.99)))
print('--4 bias-variance kNN')
f=lambda x: np.sin(2*np.pi*x); sig=0.3; nn=40; x0=0.25; R=20000
for kk in (1,5,15,40):
    preds=np.empty(R)
    for r in range(R):
        X=rng.random(nn); Y=f(X)+sig*rng.normal(size=nn); idx=np.argsort(np.abs(X-x0))[:kk]; preds[r]=Y[idx].mean()
    bias=preds.mean()-f(x0); var=preds.var()
    y0=f(x0)+sig*rng.normal(size=R); mse=np.mean((y0-preds)**2)
    print(kk,'bias',bias,'bias2',bias**2,'var',var,'noise',sig**2,'sum',bias**2+var+sig**2,'MSE direct',mse)
print('--5 WLS')
beta=1.0; m=40; x=np.linspace(0.5,3,m); R=20000; ols=[];cov_n=0;cov_s=0;cov_w=0;se_n=[];se_s=[]; wls=[]
X=np.c_[np.ones(m),x]
covs=dict(n=0,h=0,w=0)
sdv=[]
for _ in range(R):
    y=0.5+beta*x+0.4*x*rng.normal(size=m)  # sd proportional to x
    b=np.linalg.lstsq(X,y,rcond=None)[0]; res=y-X@b; XtXi=np.linalg.inv(X.T@X)
    s2=res@res/(m-2); sen=math.sqrt(s2*XtXi[1,1]); 
    meat=X.T@(X*res[:,None]**2); Vh=XtXi@meat@XtXi*(m/(m-2)); seh=math.sqrt(Vh[1,1])
    w=1/x**2; Xw=X*np.sqrt(w)[:,None]; yw=y*np.sqrt(w); bw=np.linalg.lstsq(Xw,yw,rcond=None)[0]; rw=yw-Xw@bw; s2w=rw@rw/(m-2); sew=math.sqrt(s2w*np.linalg.inv(Xw.T@Xw)[1,1])
    t=stats.t.ppf(0.975,m-2)
    covs['n']+=abs(b[1]-beta)<t*sen; covs['h']+=abs(b[1]-beta)<t*seh; covs['w']+=abs(bw[1]-beta)<t*sew
    ols.append(b[1]); wls.append(bw[1]); se_n.append(sen); se_s.append(seh)
print('OLS sd',np.std(ols),'mean naive se',np.mean(se_n),'mean sandwich se',np.mean(se_s),'WLS sd',np.std(wls)); print({k:v/R for k,v in covs.items()})
print('--6 QMC')
d=5; ex=(math.e-1)**d
def f5(x): return np.exp(x.sum(1))
for m_ in (8,10,12,14,16):
    N_=2**m_; errs_mc=[];errs_q=[]
    for r in range(30):
        errs_mc.append(abs(f5(rng.random((N_,d))).mean()-ex))
        errs_q.append(abs(f5(qmc.Sobol(d,scramble=True,seed=r).random_base2(m_)).mean()-ex))
    print('N',N_,'MC rms',np.sqrt(np.mean(np.square(errs_mc))),'Sobol rms',np.sqrt(np.mean(np.square(errs_q))))
print('exact',ex,'sigma of f',math.sqrt((math.e**2-1)**d/2**d-ex**2) if False else math.sqrt(((math.exp(2)-1)/2)**d-ex**2))
print('--7 Mahalanobis')
rho=0.9; S=np.array([[1,rho],[rho,1]]); Si=np.linalg.inv(S)
for pt in ([1,-1],[1,1],[3,3],[2,-2]):
    v=np.array(pt,float); print(pt,'eucl',np.linalg.norm(v),'D2',v@Si@v,'p',stats.chi2.sf(v@Si@v,2))
Z=rng.multivariate_normal([0,0],S,10**6); D2=np.einsum('ij,jk,ik->i',Z,Si,Z); print('frac D2>9.21',np.mean(D2>stats.chi2.isf(0.01,2)),'mean D2',D2.mean())
print('eucl radius>3.0 frac',np.mean(np.linalg.norm(Z,axis=1)>3))
for d in (10,100): print(d,'chi2 mean',d,'sd',math.sqrt(2*d),'99% quantile',stats.chi2.isf(0.01,d))
print('--8 Fisher z')
r=0.6;n=30; z=np.arctanh(r); se=1/math.sqrt(n-3); print('z',z,'se',se,'CI',np.tanh([z-1.96*se,z+1.96*se]))
cov=0;R=20000
for _ in range(R):
    Z=rng.multivariate_normal([0,0],[[1,0.6],[0.6,1]],n); rr=np.corrcoef(Z.T)[0,1]; zz=np.arctanh(rr); cov+=abs(zz-np.arctanh(0.6))<1.96*se
print('coverage',cov/R)
# naive r +- 1.96 (1-r^2)/sqrt(n)
cov=0
for _ in range(R):
    Z=rng.multivariate_normal([0,0],[[1,0.6],[0.6,1]],n); rr=np.corrcoef(Z.T)[0,1]; cov+=abs(rr-0.6)<1.96*(1-rr**2)/math.sqrt(n)
print('naive coverage',cov/R)
print('test r=0 critical |r| at n=30',math.tanh(1.96/se) , 't based', (lambda t: t/math.sqrt(t*t+n-2))(stats.t.ppf(0.975,n-2)))
# AR(1) data effective n
print('--9 Wald/score/LR')
n=10;S_=36;l0=2.5; lh=S_/n
LR=2*n*(lh*math.log(lh/l0)-(lh-l0)); W=n*(lh-l0)**2/lh; Sc=n*(lh-l0)**2/l0
print('lhat',lh,'LR',LR,'Wald',W,'Score',Sc,'p',stats.chi2.sf([LR,W,Sc],1),'exact two-sided',min(1,2*stats.poisson.sf(S_-1,n*l0)))
# reparam
th=math.log(lh); th0=math.log(l0); Wth=(th-th0)**2*n*lh  # info for theta=ln lam is n*lam
print('Wald on log scale',Wth,'p',stats.chi2.sf(Wth,1))
for Sx in (50,):
    pass
n=10;S_=8;l0=2.5; lh=S_/n; LR=2*n*(lh*math.log(lh/l0)-(lh-l0)); W=n*(lh-l0)**2/lh; Sc=n*(lh-l0)**2/l0; print('S=8',LR,W,Sc)
n=3;S_=0.0
# size under H0 for small sample
def size(stat,n,l0,crit=3.841,R=200000):
    Sx=rng.poisson(n*l0,R); lh=Sx/n
    with np.errstate(all='ignore'):
        if stat=='W': t=np.where(lh>0,n*(lh-l0)**2/lh,np.inf)
        elif stat=='S': t=n*(lh-l0)**2/l0
        else: t=np.where(lh>0,2*n*(lh*np.log(lh/l0)-(lh-l0)),2*n*l0)
    return np.mean(t>crit)
for st in 'WSL': print(st,'size n=5,l0=1',size(st,5,1.0),'n=20,l0=1',size(st,20,1.0))
print('--10 winners curse')
M=100;R=20000;obs_sel=[];tru_sel=[]
for _ in range(R):
    th=rng.normal(0,1,M); ob=th+rng.normal(0,1,M); j=ob.argmax(); obs_sel.append(ob[j]); tru_sel.append(th[j])
print('selected observed',np.mean(obs_sel),'selected true',np.mean(tru_sel),'shrunk obs/2',np.mean(obs_sel)/2)
print('E max of 100 N(0,2)',np.sqrt(2)*stats.norm.isf(1/(100)) )
print('--11 MoM vs MLE gamma')
k0=2.0;n=100;R=4000;mm=[];ml=[]
for _ in range(R):
    x=rng.gamma(k0,1.0,n); mom=x.mean()**2/x.var()
    s=math.log(x.mean())-np.log(x).mean(); 
    kk=optimize.brentq(lambda k: math.log(k)-special.digamma(k)-s,1e-3,1e3)
    mm.append(mom);ml.append(kk)
print('MoM mean sd',np.mean(mm),np.std(mm),'MLE',np.mean(ml),np.std(ml),'ratio of variances',np.var(mm)/np.var(ml))
print('CR bound sd for k (theta known? no, theta unknown)', )
tri=special.polygamma(1,k0); print('trigamma',tri,'asymp var MLE (theta unknown)',k0/(n*(k0*tri-1)))
