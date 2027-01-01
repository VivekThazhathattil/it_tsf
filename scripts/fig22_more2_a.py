import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import stats, special
rng=np.random.default_rng(22)
# A EM monotonicity
n=400;z=rng.random(n)<0.6;x=np.where(z,rng.normal(3,1.5,n),rng.normal(0,1,n))
def ll(x,pi,mu,sg): return np.sum(np.log(sum(p*stats.norm.pdf(x,m,s) for p,m,s in zip(pi,mu,sg))))
def em(x,pi,mu,sg,it=60):
    out=[ll(x,pi,mu,sg)]
    for _ in range(it):
        w=np.array([p*stats.norm.pdf(x,m,s) for p,m,s in zip(pi,mu,sg)]);r=w/w.sum(0)
        Nk=r.sum(1);pi=Nk/len(x);mu=(r@x)/Nk;sg=np.sqrt((r*(x[None]-mu[:,None])**2).sum(1)/Nk);out.append(ll(x,pi,mu,sg))
    return out,(pi,mu,sg)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
starts=[([.5,.5],[-1,1],[1,1]),([.5,.5],[2,2.5],[2,2]),([.2,.8],[-3,6],[.5,.5]),([.5,.5],[5,5.2],[.3,.3])]
for (pi,mu,sg),c,l in zip(starts,'krbc',['-','--','-.',':']):
    out,fin=em(x,np.array(pi,float),np.array(mu,float),np.array(sg,float))
    ax[0].plot(range(len(out)),np.array(out)+815.75,c+l,marker='o',ms=2);print('start',mu,'ll0',out[0],'final',out[-1],'mono',np.all(np.diff(out)>=-1e-9),'fin',fin)
ax[0].set_xlim(0,60);ax[0].set_xlabel('iteration $t$');ax[0].set_ylabel('$\\ln L(\\theta_t)+815.75$');ax[0].set_ylim(-25,2)
# slice in mu2 with minoriser
pi=np.array([.5,.5]);mu=np.array([-1.,1.]);sg=np.array([1.,1.])
for _ in range(3):
    w=np.array([p*stats.norm.pdf(x,m,s) for p,m,s in zip(pi,mu,sg)]);r=w/w.sum(0);Nk=r.sum(1);pi=Nk/n;mu=(r@x)/Nk;sg=np.sqrt((r*(x[None]-mu[:,None])**2).sum(1)/Nk)
w=np.array([p*stats.norm.pdf(x,m,s) for p,m,s in zip(pi,mu,sg)]);r=w/w.sum(0)
m2=np.linspace(0,6,300);L=[];B=[]
for v in m2:
    mm=np.array([mu[0],v]);L.append(ll(x,pi,mm,sg))
    B.append(sum(np.sum(r[k]*(np.log(pi[k]*stats.norm.pdf(x,mm[k],sg[k]))-np.log(r[k]))) for k in range(2)))
L=np.array(L);B=np.array(B);i0=np.argmin(abs(m2-mu[1]))
ax[1].plot(m2,L,'k-',label='$\\ln L(\\mu_2)$');ax[1].plot(m2,B,'r--',label='EM minoriser $F(\\mu_2)$ at current $\\theta_t$')
Nk=r.sum(1);mnew=(r[1]@x)/Nk[1];ax[1].plot([mu[1]],[L[i0]],'ko',ms=4);ax[1].plot([mnew],[B[np.argmin(abs(m2-mnew))]],'rs',ms=4)
ax[1].set_xlabel('mean $\\mu_2$ of component 2');ax[1].set_ylabel('log-likelihood');ax[1].legend(fontsize=8,loc='lower right');ax[1].set_ylim(-1150,-800)
fig.tight_layout()
fs.save(fig,'ch22_more2_em',params=dict(n=n))
print('touch',L[i0],B[i0],'max B at',m2[B.argmax()],'mnew',mnew,'L(mnew)',np.interp(mnew,m2,L),'B(mnew)',np.interp(mnew,m2,B),'L(mu2) now',L[i0],'B>=L violated',np.sum(B>L+1e-6))
# B MAP vs ML
a=b=2;k,nn=3,3;p=np.linspace(0.001,.999,999)
post=stats.beta(a+k,b+nn-k)
th=np.log(p/(1-p));dens_th=post.pdf(p)*p*(1-p)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].plot(p,post.pdf(p),'k-',label='posterior Beta$(5,2)$');ax[0].plot(p,stats.beta(a,b).pdf(p),'b-.',label='prior Beta$(2,2)$')
ax[0].axvline(1,color='r',ls='--',lw=1,label='ML $=1$');ax[0].axvline(0.8,color='g',ls=':',label='MAP $=0.8$');ax[0].axvline(5/7,color='m',ls='-.',lw=1,label='mean $=0.714$')
ax[0].set_xlabel('success probability $p$');ax[0].set_ylabel('density in $p$');ax[0].legend(fontsize=7,loc='upper left');ax[0].set_ylim(0,3.4)
ax[1].plot(th,dens_th,'k-',label='posterior density in $\\theta=\\ln\\frac{p}{1-p}$');t0=np.log(0.8/0.2);ax[1].axvline(t0,color='g',ls=':',label='MAP of $p$ ($0.8$) mapped to $\\theta$');ax[1].axvline(th[np.argmax(dens_th)],color='c',ls='--',label='mode in $\\theta$ ($p=0.714$)')
ax[1].set_xlim(-3,5);ax[1].set_ylim(0,0.62);ax[1].set_xlabel('log-odds $\\theta$');ax[1].set_ylabel('density in $\\theta$');ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout()
fs.save(fig,'ch22_more2_map')
print('mode theta ->p',1/(1+np.exp(-th[np.argmax(dens_th)])),'p-mode',5/7)
# Bayes risks over prior Beta(2,2), n=3
from scipy.special import comb,beta as B_
def pk(k,nn,a,b): return comb(nn,k)*B_(a+k,b+nn-k)/B_(a,b)
est={'ML':lambda k:k/3,'MAP':lambda k:(2+k-1)/(4+3-2),'mean':lambda k:(2+k)/7,'median':lambda k:stats.beta(2+k,2+3-k).median()}
for nm,f in est.items():
    r=0
    for k in range(4):
        pb=stats.beta(2+k,5-k);r+=pk(k,3,2,2)*(pb.var()+(pb.mean()-f(k))**2)
    print('bayes risk',nm,r,[f(k) for k in range(4)])
# C MI significance G-test
N=500;K=8
def mi_bits(x,y,K):
    ex=np.quantile(x,np.linspace(0,1,K+1)[1:-1]);ey=np.quantile(y,np.linspace(0,1,K+1)[1:-1])
    cx=np.searchsorted(ex,x);cy=np.searchsorted(ey,y);P=np.zeros((K,K));np.add.at(P,(cx,cy),1);P/=len(x)
    px=P.sum(1,keepdims=True);py=P.sum(0,keepdims=True);m=P>0
    return np.sum(P[m]*np.log2(P[m]/(px@py)[m]))
null=np.array([mi_bits(rng.standard_normal(N),rng.standard_normal(N),K) for _ in range(3000)])
stat=2*N*np.log(2)*null;print('null mean MI',null.mean(),'pred',(K-1)**2/(2*N*np.log(2)),'chi2 mean',stat.mean(),'var',stat.var(),'pred var',2*49,'95% crit',stats.chi2(49).ppf(.95),'crit MI',stats.chi2(49).ppf(.95)/(2*N*np.log(2)))
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].hist(stat,bins=40,density=True,color='0.8',edgecolor='k');xs=np.linspace(20,110,300);ax[0].plot(xs,stats.chi2(49).pdf(xs),'r--',label='$\\chi^2_{49}$');ax[0].axvline(stats.chi2(49).ppf(.95),color='b',ls='-.',label='95\\% threshold')
ax[0].set_xlabel('$2N\\ln2\\,\\hat I$ (independent data)');ax[0].set_ylabel('density');ax[0].legend(fontsize=8)
rhos=np.array([0,0.05,0.1,0.15,0.2,0.3]);pw={}
for Kb,c,l in [(8,'k','-'),(3,'r','--')]:
    thr=stats.chi2((Kb-1)**2).ppf(.95);pw[Kb]=[]
    for rho in rhos:
        c0=0;R=600
        for _ in range(R):
            xx=rng.standard_normal(N);yy=rho*xx+np.sqrt(1-rho**2)*rng.standard_normal(N)
            c0+=2*N*np.log(2)*mi_bits(xx,yy,Kb)>thr
        pw[Kb].append(c0/R)
    ax[1].plot(rhos,pw[Kb],c+l,marker='o',ms=3,label=f'$K={Kb}$ bins per axis')
ax[1].set_xlabel('true correlation $\\rho$');ax[1].set_ylabel('detection probability');ax[1].legend(fontsize=8);ax[1].set_ylim(0,1.02)
fig.tight_layout()
fs.save(fig,'ch22_more2_gtest',params=dict(N=N,K=K))
print('power',pw,'true MI rho .1,.2',-.5*np.log2(1-.01),-.5*np.log2(1-.04))
# D Fisher matrix gamma
kk,thh,nn=3.0,2.0,100;R=1500
est=[]
for _ in range(R):
    xx=rng.gamma(kk,thh,nn);a,_,s=stats.gamma.fit(xx,floc=0);est.append((a,s))
est=np.array(est);J=np.array([[special.polygamma(1,kk),1/thh],[1/thh,kk/thh**2]]);Cov=np.linalg.inv(nn*J)
print('Gamma emp cov',np.cov(est.T),'CRB',Cov,'mean',est.mean(0),'sd k',est[:,0].std(),'theory',np.sqrt(Cov[0,0]),'k known',np.sqrt(1/(nn*special.polygamma(1,kk))),'corr',np.corrcoef(est.T)[0,1],Cov[0,1]/np.sqrt(Cov[0,0]*Cov[1,1]))
fig,ax=plt.subplots(figsize=(5.2,3.6))
ax.plot(est[:,0],est[:,1],'.',color='0.6',ms=3,label='1500 simulated MLEs')
t=np.linspace(0,2*np.pi,200);ev,U=np.linalg.eigh(Cov);r95=np.sqrt(stats.chi2(2).ppf(.95))
el=np.array([kk,thh])[:,None]+U@(r95*np.sqrt(ev)[:,None]*np.array([np.cos(t),np.sin(t)]))
ax.plot(el[0],el[1],'k-',label='95\\% ellipse from $[nJ]^{-1}$')
hw=1.96*np.sqrt(Cov[0,0]);ax.plot([kk-hw,kk+hw],[1.0,1.0],'r--',label='$\\pm1.96$ s.d. of $\\hat k$ ($\\theta$ unknown)')
hk=1.96*np.sqrt(1/(nn*J[0,0]));ax.plot([kk-hk,kk+hk],[1.15,1.15],'b-.',label='$\\pm1.96$ s.d. if $\\theta$ were known')
ax.set_xlabel('shape $k$');ax.set_ylabel('scale $\\theta$');ax.set_ylim(0.8,3.9);ax.legend(fontsize=7,loc='upper right')
fig.tight_layout()
fs.save(fig,'ch22_more2_fisher',params=dict(k=kk,theta=thh,n=nn))
inside=np.mean(np.einsum('ij,jk,ik->i',est-est.mean(0),np.linalg.inv(Cov),est-est.mean(0))<=stats.chi2(2).ppf(.95));print('coverage',inside)
# E histogram bins
nn=1000;R=400;hs=np.linspace(0.08,1.5,30);mise=[];entm=[];ents=[]
xg=np.linspace(-5,5,2001);fg=stats.norm.pdf(xg);dx=xg[1]-xg[0]
for h in hs:
    ise=[];es=[]
    for _ in range(R//4):
        xx=rng.standard_normal(nn);edges=np.arange(-6,6+h,h);cnt,_=np.histogram(xx,edges);fh=cnt/(nn*h)
        idx=np.clip(np.searchsorted(edges,xg,side='right')-1,0,len(fh)-1);ise.append(np.sum((fh[idx]-fg)**2)*dx)
        pj=cnt/nn;m=pj>0;es.append(-np.sum(pj[m]*np.log2(pj[m]/h)))
    mise.append(np.mean(ise));entm.append(np.mean(es));ents.append(np.std(es))
mise=np.array(mise);entm=np.array(entm);ents=np.array(ents)
Rf=1/(4*np.sqrt(np.pi));amise=1/(nn*hs)+hs**2*Rf/12
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].loglog(hs,mise,'ko',ms=3,label='simulated MISE');ax[0].loglog(hs,amise,'r--',label='AMISE $=\\frac{1}{nh}+\\frac{h^2}{12}R(f\')$')
hst=(6/(Rf*nn))**(1/3);ax[0].axvline(hst,color='b',ls='-.',label=f'$h^*={hst:.2f}$');ax[0].set_xlabel('bin width $h$ ($\\sigma=1$)');ax[0].set_ylabel('mean integrated squared error');ax[0].legend(fontsize=8,loc='upper center');ax[0].set_ylim(1e-3,1)
ax[1].semilogx(hs,entm,'k-',label='mean histogram estimate');ax[1].fill_between(hs,entm-ents,entm+ents,color='0.85');ax[1].axhline(0.5*np.log2(2*np.pi*np.e),color='r',ls='--',label='true $h=2.047$ bit');ax[1].set_xlabel('bin width $h$');ax[1].set_ylabel('estimated differential entropy (bit)');ax[1].legend(fontsize=8,loc='lower center')
fig.tight_layout()
fs.save(fig,'ch22_more2_bins',params=dict(n=nn))
print('h*',hst,'scott',3.49/nn**(1/3),'FD',2*1.349/nn**(1/3),'min MISE at',hs[mise.argmin()],mise.min(),'amise min',amise.min(),'ent at h*',np.interp(hst,hs,entm),'ent at .08',entm[0],ents[0],'ent at 1.5',entm[-1])
for hh in (0.1,0.35,1.0): print(hh,np.interp(hh,hs,entm),np.interp(hh,hs,ents),np.interp(hh,hs,mise))
