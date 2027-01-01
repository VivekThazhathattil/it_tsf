import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import stats
L2=np.log(2);rng=np.random.default_rng(3)
def H(p): p=np.asarray(p,float).ravel();p=p[p>0];return -np.sum(p*np.log2(p))
# A: joint table wall shear stress (rows) vs outer u' (cols), counts out of 1000
N=np.array([[180,80,20],[90,200,90],[30,120,190]]);P=N/N.sum();px=P.sum(1);py=P.sum(0)
Hx,Hy,Hxy=H(px),H(py),H(P);I=Hx+Hy-Hxy
Dkl=np.sum(P*np.log2(P/np.outer(px,py)))
print('A',px,py,Hx,Hy,Hxy,I,Dkl,I/min(Hx,Hy),'Hy|x',Hxy-Hx,'Hx|y',Hxy-Hy)
fig,ax=plt.subplots(1,2,figsize=(8,3.2))
for a,M,t in zip(ax,[P,np.outer(px,py)],['joint','product']):
    im=a.imshow(M,cmap='Greys',vmin=0,vmax=.2,origin='lower')
    for i in range(3):
        for j in range(3): a.text(j,i,'%.3f'%M[i,j],ha='center',va='center',color='w' if M[i,j]>.12 else 'k',fontsize=9)
    a.set_xticks(range(3));a.set_yticks(range(3));a.set_xticklabels(['low','mid','high']);a.set_yticklabels(['low','mid','high'])
    a.set_xlabel("outer-layer $u'$ class $Y$");a.set_ylabel("wall shear class $X$")
fig.tight_layout()
fs.save(fig,'ch20_more3_table',params=dict(N=N.tolist()))
# B: triangle inequality
def mi_vi(Pj):
    px=Pj.sum(1);py=Pj.sum(0);I=H(px)+H(py)-H(Pj);return I,H(Pj)-I  # I, VI
viol=0;pts=[];pts2=[]
for _ in range(20000):
    Pj=rng.dirichlet(rng.choice([.2,1,3])*np.ones(8)).reshape(2,2,2)  # X,Y,Z binary
    def d(a,b,c=None):
        M=Pj.sum(c) if c is not None else Pj
        return M
    Pxy=Pj.sum(2);Pyz=Pj.sum(0);Pxz=Pj.sum(1)
    vxy,vyz,vxz=[mi_vi(M)[1] for M in (Pxy,Pyz,Pxz)]
    nxy,nyz,nxz=[1-mi_vi(M)[0]/min(H(M.sum(1)),H(M.sum(0))) if min(H(M.sum(1)),H(M.sum(0)))>1e-9 else np.nan for M in (Pxy,Pyz,Pxz)]
    pts.append((vxz,vxy+vyz));pts2.append((nxz,nxy+nyz))
pts=np.array(pts);pts2=np.array(pts2);ok=~np.isnan(pts2).any(1);pts2=pts2[ok]
print('B VI violations',np.sum(pts[:,0]>pts[:,1]+1e-12),'naive violations',np.sum(pts2[:,0]>pts2[:,1]+1e-12),len(pts2))
# explicit counterexample for the naive 1-I/min(H) : search
best=None
for _ in range(20000):
    Pj=rng.dirichlet(.5*np.ones(8)).reshape(2,2,2);Pxy=Pj.sum(2);Pyz=Pj.sum(0);Pxz=Pj.sum(1)
    f=lambda M:1-mi_vi(M)[0]/min(H(M.sum(1)),H(M.sum(0)))
    try: s=f(Pxz)-f(Pxy)-f(Pyz)
    except: continue
    if np.isfinite(s) and (best is None or s>best[0]): best=(s,Pj)
print('worst naive',best[0]);
fig,ax=plt.subplots(1,2,figsize=(8,3.4))
ax[0].plot(pts[:,1],pts[:,0],'k.',ms=2);t=[0,3];ax[0].plot(t,t,'r--');ax[0].set_xlabel('$d(X,Y)+d(Y,Z)$ (bit)');ax[0].set_ylabel('$d(X,Z)$ (bit)');ax[0].text(.1,2.2,'$d=H(X|Y)+H(Y|X)$',fontsize=9)
ax[1].plot(pts2[:,1],pts2[:,0],'k.',ms=2);t=[0,2];ax[1].plot(t,t,'r--');ax[1].set_xlabel('$\\delta(X,Y)+\\delta(Y,Z)$');ax[1].set_ylabel('$\\delta(X,Z)$');ax[1].text(.05,1.4,'$\\delta=1-I/\\min(H(X),H(Y))$',fontsize=9)
fig.tight_layout()
fs.save(fig,'ch20_more3_triangle',params=dict(trials=20000))
# C: G-test null distribution, 2x2
Nn=400;px_=np.array([.7,.3]);py_=np.array([.8,.2])
G=[]
for _ in range(20000):
    c=rng.multinomial(Nn,np.outer(px_,py_).ravel()).reshape(2,2)/Nn
    mx=c.sum(1);my=c.sum(0);m=c>0
    G.append(2*Nn*L2*(H(mx)+H(my)-H(c)))
G=np.array(G);print('C mean G',G.mean(),'frac>3.84',np.mean(G>3.84))
tab=np.array([[300,50],[40,10.]]); 
tab=np.array([[266,54],[ 54,26.]]);Pt=tab/tab.sum();It=H(Pt.sum(1))+H(Pt.sum(0))-H(Pt);print('Itab',It,2*400*L2*It,stats.chi2.sf(2*400*L2*It,1),tab.sum(1),tab.sum(0))
fig,ax=plt.subplots(figsize=(5,3.3));ax.hist(G,bins=np.linspace(0,10,41),density=True,color='0.75',label='simulated $G$ (independent data)')
x=np.linspace(.05,10,300);ax.plot(x,stats.chi2.pdf(x,1),'r-',label='$\\chi^2_1$');ax.axvline(3.84,color='b',ls='--',label='5% point 3.84');ax.set_ylim(0,1.2);ax.set_xlabel('$G=2N\\ln2\\;\\hat I$');ax.set_ylabel('PDF');ax.legend()
fig.tight_layout()
fs.save(fig,'ch20_more3_gtest',params=dict(N=Nn))
# D: inter-burst times, gamma entropy at fixed mean
mu=5.0;ks=np.linspace(.5,8,60)
hg=lambda k,mu:(stats.gamma(k,scale=mu/k).entropy())/L2
print('D exp h',hg(1,mu),np.log2(np.e*mu),'k=3',hg(3,mu),'k=0.5',hg(.5,mu),'Delta .1:',np.log2(np.e*mu/.1))
fig,ax=plt.subplots(1,2,figsize=(8,3.3));t=np.linspace(0,20,400)
for k,c,l in zip([.5,1,3],'brk',['--','-',':']): ax[0].plot(t,stats.gamma(k,scale=mu/k).pdf(t),c+l,label='$k=%g$'%k)
ax[0].set_xlabel('inter-burst time $T$ (ms)');ax[0].set_ylabel('PDF (1/ms)');ax[0].legend();ax[0].set_ylim(0,.5)
ax[1].plot(ks,[hg(k,mu) for k in ks],'k-');ax[1].axhline(hg(1,mu),color='r',ls='--');ax[1].set_xlabel('shape $k$ (mean fixed at 5 ms)');ax[1].set_ylabel('$h(T)$ (bit, $T$ in ms)')
fig.tight_layout()
fs.save(fig,'ch20_more3_gammaent')
# E: typical set
n=100;p=.1;k=np.arange(n+1);pk=stats.binom.pmf(k,n,p);Hb=H([p,1-p]);lp=-(k*np.log2(p)+(n-k)*np.log2(1-p))
print('E Hb',Hb,'nH',n*Hb,'P(all zeros)',(1-p)**n,'-log2',-n*np.log2(1-p),'P(k=10 seq)',2**-lp[10],'P(k in 5..15)',pk[5:16].sum(),'P typ eps=.1',pk[(np.abs(lp/n-Hb)<=.1)].sum(),'cnt k=10',stats.binom.pmf(10,n,p)/2**-lp[10])
mask=np.abs(lp/n-Hb)<=.1;print('k range',k[mask].min(),k[mask].max(),'|T| log2',np.log2(sum(stats.comb(n,kk) for kk in k[mask]) if False else np.sum([__import__('math').comb(n,int(kk)) for kk in k[mask]])))
fig,ax=plt.subplots(1,2,figsize=(8,3.3))
ax[0].semilogy(k,2.0**-lp,'k-',label='prob. of one sequence');ax[0].axhline(2**-(n*Hb),color='r',ls='--',label='$2^{-nH}$');ax[0].axvspan(k[mask].min(),k[mask].max(),color='0.9');ax[0].set_xlabel('number of ones $k$ in the sequence');ax[0].set_ylabel('probability of one sequence');ax[0].legend(fontsize=8)
ax[1].plot(k,pk,'b-',label='$\\Pr(\\#\\mathrm{ones}=k)$');ax[1].axvspan(k[mask].min(),k[mask].max(),color='0.9');ax[1].plot([0],[pk[0]],'ro',label='all-zeros sequence');ax[1].set_xlim(-2,30);ax[1].set_xlabel('number of ones $k$');ax[1].set_ylabel('probability');ax[1].legend()
fig.tight_layout()
fs.save(fig,'ch20_more3_typical')
