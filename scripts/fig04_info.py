from figstyle import *
from scipy.optimize import minimize_scalar
def H(p): p=np.clip(p,1e-300,1); return -(p*np.log2(p)).sum(-1)
def hb(x): x=np.clip(x,1e-300,1-1e-16); return -x*np.log2(x)-(1-x)*np.log2(1-x)
def MI(px,W): py=px@W; return H(py)-px@H(W)
def Dkl(p,q):
    m=p>0; return (p[m]*np.log2(p[m]/q[m])).sum()
# --- saddle point (Z-channel: 0->0 surely, 1->(0.5,0.5))
W=np.array([[1,0],[0.5,0.5]]); pis=np.linspace(0,1,401)
I=np.array([MI(np.array([1-p,p]),W) for p in pis]); ps=pis[I.argmax()]; Cz=I.max()
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.plot(pis,I,'k-',lw=2,label=r'$I(X;Y)=\min_Q D(P_{Y|X}\|Q\,|\,\pi)$')
for k,p0 in enumerate([0.1,0.7]):
    Q=np.array([1-p0,p0])@W; f=[(1-p)*Dkl(W[0],Q)+p*Dkl(W[1],Q) for p in pis]
    ax.plot(pis,f,color=['b','m'][k],ls=LS[k+2],label=r'$D(P_{Y|X}\|Q\,|\,\pi)$, $Q=P_Y^{\pi_0=%.1f}$'%p0); ax.plot(p0,MI(np.array([1-p0,p0]),W),'o',color=['b','m'][k],ms=4)
Qs=np.array([1-ps,ps])@W; f=[(1-p)*Dkl(W[0],Qs)+p*Dkl(W[1],Qs) for p in pis]
ax.plot(pis,f,'r--',label=r'$Q=Q^*=P_Y^{\pi^*}$ (flat at $C$)'); ax.plot(ps,Cz,'r*',ms=9)
ax.set_xlim(0,1); ax.set_ylim(0,0.75); ax.set_xlabel(r'input distribution $\pi_X(1)$'); ax.set_ylabel('bits'); ax.legend(loc='upper right',fontsize=7.5)
ax.annotate(r'saddle point $(Q^*,\pi^*)$',(ps,Cz),(0.04,0.5),arrowprops=dict(arrowstyle='->'),fontsize=9)
save(fig,'ch04_saddle',params=dict(channel='Z(0.5)',pi_star=float(ps),C=float(Cz)))
# --- concavity in P_X, convexity in channel
fig,(a,b)=plt.subplots(1,2,figsize=(6.4,3.0)); p=np.linspace(0,1,401)
for k,(nm,Wc) in enumerate([('BSC(0.11)',np.array([[.89,.11],[.11,.89]])),('BEC(0.3)',np.array([[.7,.3,0],[0,.3,.7]])),('Z(0.5)',W)]):
    v=[MI(np.array([1-q,q]),Wc) for q in p]; a.plot(p,v,color='krb'[k],ls=LS[k],label=nm); a.plot(p[np.argmax(v)],max(v),'o',color='krb'[k],ms=4)
a.set_xlim(0,1); a.set_ylim(0,1); a.set_xlabel(r'$\pi_X(1)$'); a.set_ylabel(r'$I(X;Y)$ [bits]'); a.legend(loc='lower center',fontsize=8)
d=np.linspace(0,1,401)
for k,(nm,px) in enumerate([('uniform input',0.5),(r'$\pi_X(1)=0.2$',0.2)]):
    v=[MI(np.array([1-px,px]),np.array([[1-x,x],[x,1-x]])) for x in d]; b.plot(d,v,color='kr'[k],ls=LS[k],label=nm)
b.plot([0.1,0.9],[MI(np.array([.5,.5]),np.array([[.9,.1],[.1,.9]]))]*2,'bo',ms=4); b.plot([0,1],[1,1],'b:',lw=0.8)
b.text(0.5,0.45,'curve lies below chord',fontsize=8,ha='center')
b.set_xlim(0,1); b.set_ylim(0,1); b.set_xlabel(r'BSC crossover $\delta$'); b.set_ylabel(r'$I(X;Y)$ [bits]'); b.legend(loc='lower left',fontsize=8,bbox_to_anchor=(0.0,0.0))
fig.tight_layout(); save(fig,'ch04_mi_concave_convex',params={})
# --- DPI Gaussian
n=np.linspace(0,60,300); fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(n,.5*np.log2(1+n),'k-',lw=2,label=r'$I(\theta;X^n)=I(\theta;T)$')
for k,s in enumerate([0.01,0.1,1.0]): ax.plot(n,.5*np.log2(1+n/(1+n*s)),color='rbc'[k],ls=LS[k+1],label=r'$I(\theta;\hat\theta)$, $\sigma^2=%g$'%s)
ax.set_xlim(0,60); ax.set_ylim(0,3.0); ax.set_xlabel(r'sample size $n$'); ax.set_ylabel('bits'); ax.legend(fontsize=8)
save(fig,'ch04_dpi_gauss',params=dict(prior='N(0,1)',noise='N(0,1)'))
# --- Blahut-Arimoto on ternary channel + simplex contours
Wt=np.array([[.9,.1,0],[.1,.8,.1],[0,.3,.7]])
def BA(Wc,it=60):
    p=np.ones(len(Wc))/len(Wc); tr=[p.copy()]; lo=[];hi=[]
    for _ in range(it):
        q=p@Wc; d=np.array([Dkl(Wc[i],q) for i in range(len(Wc))]); lo.append((p*d).sum()); hi.append(d.max()); p=p*2**d; p/=p.sum(); tr.append(p.copy())
    return p,np.array(tr),np.array(lo),np.array(hi)
pst,tr,lo,hi=BA(Wt)
T=lambda P: np.stack([P[...,1]+P[...,2]/2,P[...,2]*np.sqrt(3)/2],-1)
fig,(a,b)=plt.subplots(1,2,figsize=(6.4,3.0),gridspec_kw=dict(width_ratios=[1.15,1]))
N=200; g=np.array([[i/N,j/N,1-i/N-j/N] for i in range(N+1) for j in range(N+1-i)]); xy=T(g); z=np.array([MI(q,Wt) for q in g])
tc=a.tricontourf(xy[:,0],xy[:,1],z,levels=14,cmap='Greys'); fig.colorbar(tc,ax=a,label=r'$I(X;Y)$ [bits]',shrink=0.8)
tt=T(tr); a.plot(tt[:,0],tt[:,1],'r.-',ms=3,lw=0.8); a.plot(*T(pst),'r*',ms=9); a.plot(*T(tr[0]),'ko',ms=4,mfc='w')
a.plot([0,1,.5,0],[0,0,np.sqrt(3)/2,0],'k-',lw=0.8); a.set_aspect('equal'); a.axis('off')
for s,x in [('$\\delta_0$',(-.05,-.05)),('$\\delta_1$',(1.0,-.05)),('$\\delta_2$',(.45,.9))]: a.text(*x,s)
Cz3=MI(pst,Wt); b.semilogy(np.arange(1,len(lo)+1),hi-lo,'r-'); b.set_xlabel('iteration'); b.set_ylabel(r'$\max_x D(P_x\|P_Y)-I$ [bits]'); b.set_xlim(0,60)
fig.tight_layout(); save(fig,'ch04_simplex_ba',params=dict(W=Wt.tolist(),C=float(Cz3),p_star=pst.tolist()))
print('C ternary',Cz3,pst,'Z',ps,Cz)
# --- capacities
d=np.linspace(0,1,401); fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(d,1-hb(d),'k-',label=r'BSC: $1-h_b(\delta)$'); ax.plot(d,1-d,'r--',label=r'BEC: $1-\epsilon$')
Zc=[max(MI(np.array([1-q,q]),np.array([[1,0],[x,1-x]])) for q in np.linspace(0,1,801)) for x in d]
ax.plot(d,Zc,'b-.',label='Z-channel (1 flips to 0 w.p. $p$)')
ax.set_xlim(0,1); ax.set_ylim(0,1); ax.set_xlabel(r'noise parameter ($\delta$, $\epsilon$ or $p$)'); ax.set_ylabel(r'capacity $C$ [bits/use]'); ax.legend(fontsize=8)
save(fig,'ch04_capacities',params={})
