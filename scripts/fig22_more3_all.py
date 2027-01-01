import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import stats, optimize
from scipy.spatial import cKDTree
from scipy.special import digamma
rng=np.random.default_rng(11);L2=np.log(2)
# A: model selection for mean velocity profile
n=40;Ret=1000;yd=np.geomspace(.03,1,n);yp=Ret*yd
def m2(yp,k,B,Pi): return np.log(yp)/k+B+2*Pi/k*np.sin(np.pi*yp/Ret/2)**2
U=m2(yp,.41,5.0,.45)+rng.normal(0,.12,n)
f1=lambda y,k,B:np.log(y)/k+B
f2=m2
f3=lambda y,C,a:C*y**a
f4=lambda y,a,b,c:a+b*np.log(y)+c*np.log(y)**2
res={}
for nm,f,p0,k in [('log law',f1,[.4,5],2),('log law + wake',f2,[.4,5,.4],3),('power law',f3,[8,.1],2),('quadratic in $\\ln y^+$',f4,[2,2,0],3)]:
    p,_=optimize.curve_fit(f,yp,U,p0=p0,maxfev=20000);rss=np.sum((U-f(yp,*p))**2)
    aic=n*np.log(rss/n)+2*k;bic=n*np.log(rss/n)+k*np.log(n);res[nm]=(p,rss,k,aic,bic,f)
    print(nm,np.round(p,3),'rss %.4f'%rss,'aic %.2f bic %.2f'%(aic,bic))
aics=np.array([v[3] for v in res.values()]);bics=np.array([v[4] for v in res.values()])
wa=np.exp(-(aics-aics.min())/2);wa/=wa.sum();wb=np.exp(-(bics-bics.min())/2);wb/=wb.sum()
print('dAIC',aics-aics.min(),'dBIC',bics-bics.min(),'wA',wa,'wB',wb)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].semilogx(yp,U,'k.',ms=4,label='data');yy=np.geomspace(yp.min(),Ret,200)
for (nm,v),c,l in zip(res.items(),'rbcm',['-','--','-.',':']): ax[0].semilogx(yy,v[5](yy,*v[0]),c+l,label=nm)
ax[0].set_xlabel('$y^+$');ax[0].set_ylabel('$U^+$');ax[0].legend(fontsize=7,loc='lower right')
x=np.arange(4);ax[1].bar(x-.2,aics-aics.min(),.4,color='0.4',label='$\\Delta$AIC');ax[1].bar(x+.2,bics-bics.min(),.4,color='0.8',label='$\\Delta$BIC');ax[1].set_xticks(x);ax[1].set_xticklabels(['log','log+wake','power','quad.'],fontsize=8);ax[1].set_ylabel('$\\Delta$ (lower is better)');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more3_models',params=dict(n=n,Ret=Ret,truth=(.41,5,.45),sigma=.12))
# B: KSG MI
def ksg(x,y,k=4):
    x=x.reshape(len(x),-1);y=y.reshape(len(y),-1);N=len(x);z=np.hstack([x,y]);t=cKDTree(z);d=t.query(z,k+1,p=np.inf)[0][:,-1]
    tx=cKDTree(x);ty=cKDTree(y);nx=np.array([len(tx.query_ball_point(x[i],d[i]-1e-12,p=np.inf))-1 for i in range(N)]);ny=np.array([len(ty.query_ball_point(y[i],d[i]-1e-12,p=np.inf))-1 for i in range(N)])
    return (digamma(k)+digamma(N)-np.mean(digamma(nx+1)+digamma(ny+1)))/L2
Nn=3000;tau=rng.normal(size=Nn);eta=rng.normal(size=Nn)
mods={'M1: linear, $\\rho=0.7$':.7*tau+np.sqrt(1-.49)*eta,'M2: amplitude only':np.abs(tau)+.3*eta,'M3: unrelated':eta}
out={}
for nm,m in mods.items():
    I=ksg(tau,m);rho=np.corrcoef(tau,m)[0,1];out[nm]=(I,rho,np.sqrt(1-2**(-2*max(I,0))));print(nm,'I',I,'corr',rho,'rhoI',out[nm][2])
print('analytic M1',-.5*np.log2(1-.49))
fig,ax=plt.subplots(1,3,figsize=(9.6,3.1))
for a,(nm,m) in zip(ax,mods.items()):
    a.plot(tau[:800],m[:800],'k.',ms=2);a.set_xlabel('true stress $\\tau$ (normalised)');a.set_ylabel('model $m$');a.text(.03,.9,'$I=%.2f$ bit\n$\\rho=%.2f$'%(out[nm][0],out[nm][1]),transform=a.transAxes,va='top',fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more3_closure',params=dict(N=Nn,k=4))
# C: bootstrap CI for the mean of a correlated record
from scipy.signal import lfilter
def ar_fast(phi,N,reps):
    e=rng.normal(size=(reps,N))*np.sqrt(1-phi**2);return lfilter([1],[1,-phi],e,axis=1)
phi=.95;N=2000;reps=400;B=200;TI=(1+phi)/(2*(1-phi));print('C TI',TI,'neff',N/(2*TI),'true sd mean',np.sqrt(2*TI/N))
cov={'naive iid bootstrap':0,'block bootstrap (L=8 T_I)':0,'n_eff formula':0};wid={k:[] for k in cov}
Lb=int(4*2*TI);nb=N//Lb;X=ar_fast(phi,N+Lb,reps)
for r in range(reps):
    x=X[r,:N];m=x.mean()
    bm=rng.choice(x,size=(B,N)).mean(1);lo,hi=np.percentile(bm,[2.5,97.5]);cov['naive iid bootstrap']+=(lo<=0<=hi);wid['naive iid bootstrap'].append(hi-lo)
    st=rng.integers(0,N-Lb,size=(B,nb));bm=np.array([np.concatenate([x[s0:s0+Lb] for s0 in row]).mean() for row in st]);lo,hi=np.percentile(bm,[2.5,97.5]);cov['block bootstrap (L=8 T_I)']+=(lo<=0<=hi);wid['block bootstrap (L=8 T_I)'].append(hi-lo)
    se=x.std()*np.sqrt(2*TI/N);cov['n_eff formula']+=(abs(m)<=1.96*se);wid['n_eff formula'].append(3.92*se)
for k in cov:print('C',k,cov[k]/reps,np.mean(wid[k]))
fig,ax=plt.subplots(figsize=(5.2,3.2));kk=list(cov);ax.bar(range(3),[100*cov[k]/reps for k in kk],color=['0.75','0.5','0.3']);ax.axhline(95,color='r',ls='--');ax.set_xticks(range(3));ax.set_xticklabels(['naive iid\nbootstrap','block\nbootstrap','$n_{\\rm eff}$\nformula']);ax.set_ylabel('95% interval coverage (percent)');ax.set_ylim(0,100)
fig.tight_layout()
fs.save(fig,'ch22_more3_bootstrap',params=dict(phi=phi,N=N,reps=reps,B=B))
# D: record length
def ar(phi,N,mod=0.0):
    e=rng.normal(size=N)*np.sqrt(1-phi**2);x=np.zeros(N)
    for i in range(1,N):x[i]=phi*x[i-1]+e[i]
    return x
from scipy.signal import lfilter
def ar_fast(phi,N,reps):
    e=rng.normal(size=(reps,N))*np.sqrt(1-phi**2);return lfilter([1],[1,-phi],e,axis=1)
phi=.9;Ns=[200,800,3200,12800];reps=400;sd_v=[];sd_s=[];sd_f=[]
for N in Ns:
    x=ar_fast(phi,N,reps)[:, 500 if False else 0:];v=x.var(1);s=((x-x.mean(1,keepdims=True))**3).mean(1)/v**1.5;f=((x-x.mean(1,keepdims=True))**4).mean(1)/v**2
    sd_v.append(v.std());sd_s.append(s.std());sd_f.append(f.std())
print('D sd var',sd_v,'sd skew',sd_s,'sd flat',sd_f)
Ns_=np.array(Ns);neff=Ns_*(1-phi)/(1+phi);neff2=Ns_*(1-phi**2)/(1+phi**2)
print('D pred T_I:',np.sqrt(2/neff),'pred rho^2:',np.sqrt(2/neff2),'skew',np.sqrt(6/neff),'flat',np.sqrt(24/neff))
# intermittent: lognormal amplitude modulation
def modul(phi,N,reps,sg=.4,phis=.995):
    g=ar_fast(phi,N,reps);a=ar_fast(phis,N,reps);return g*np.exp(sg*a)
xm=modul(.9,200000,8);F=(xm**4).mean()/(xm**2).mean()**2;print('flatness mod',F)
sdm=[]
for N in Ns:
    x=modul(.9,N,reps);v=x.var(1);sdm.append(v.std()/v.mean())
print('D rel sd var Gaussian',[a/1 for a in sd_v])
print('D mod relative sd var',sdm)
fig,ax=plt.subplots(figsize=(5.2,3.4));ax.loglog(Ns,np.array(sd_v),'ko',label='Gaussian AR(1), simulation');ax.loglog(Ns,np.sqrt(2/neff),'r--',label='$\\sqrt{2/n_{\\rm eff}}$, $T_I$ based');ax.loglog(Ns,np.sqrt(2/neff2),'b-',label='$\\sqrt{2/n_{\\rm eff}}$, $\\rho^2$ based');ax.loglog(Ns,sdm,'ms',label='intermittent (flatness %.0f)'%F);ax.set_xlabel('record length $N$ (samples)');ax.set_ylabel('relative std of variance estimate');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch22_more3_record',params=dict(phi=phi,reps=reps))
# E: multiple testing
m=100;z=np.concatenate([rng.normal(0,1,95),rng.normal(4.2,1,5)]);p=2*stats.norm.sf(np.abs(z));lab=np.r_[np.zeros(95),np.ones(5)]
unc=p<.05;bon=p<.05/m;o=np.argsort(p);ps=p[o];kk=np.arange(1,m+1);bh=np.nonzero(ps<=.05*kk/m)[0];kmax=bh.max()+1 if len(bh) else 0
print('E uncorrected',unc.sum(),'false',(unc&(lab==0)).sum(),'true',(unc&(lab==1)).sum(),'bonf',bon.sum(),(bon&(lab==1)).sum(),'BH',kmax,'false in BH',(lab[o][:kmax]==0).sum(),'P(any false)',1-.95**100)
fig,ax=plt.subplots(figsize=(5.2,3.4));ax.semilogy(kk,ps,'ko',ms=3,label='sorted $p$-values');ax.semilogy(kk,np.full(m,.05),'r--',label='uncorrected 0.05');ax.semilogy(kk,.05/m*np.ones(m),'b:',label='Bonferroni $0.05/100$');ax.semilogy(kk,.05*kk/m,'g-.',label='Benjamini--Hochberg line');ax.set_xlabel('rank $k$ of the test (smallest $p$ first)');ax.set_ylabel('$p$-value');ax.set_ylim(1e-6,2);ax.legend(fontsize=8,loc='lower right')
fig.tight_layout()
fs.save(fig,'ch22_more3_fdr')
