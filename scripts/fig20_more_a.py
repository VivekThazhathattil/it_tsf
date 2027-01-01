import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.optimize import minimize
# --- 1: entropy vs variance
x=np.linspace(-8,8,8001); dx=x[1]-x[0]
g=lambda x,m,s: np.exp(-(x-m)**2/(2*s*s))/np.sqrt(2*np.pi*s*s)
def h(f): f=np.clip(f,1e-300,None); return -np.sum(f*np.log2(f))*dx
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
a=2.0; s=np.sqrt(1/ (1) )  # unit variance family
sm=0.3; am=np.sqrt(1-sm**2)
cands=[('Gaussian',g(x,0,1)),('two narrow peaks',0.5*g(x,-am,sm)+0.5*g(x,am,sm)),('uniform',np.where(abs(x)<np.sqrt(3),1/(2*np.sqrt(3)),0.0))]
for (n,f),c,l in zip(cands,'krb',LS): ax[0].plot(x,f,c+'',ls=l,label=f'{n}, $h={h(f):.2f}$ bit')
ax[0].set_ylim(0,1.25);ax[0].set_xlim(-4,4);ax[0].set_xlabel('$x$ (units of $\\sigma$)');ax[0].set_ylabel('PDF $f(x)$');ax[0].legend(loc='upper right',fontsize=8)
sep=np.linspace(0,12,121); s0=0.5
hm=[];var=[]
for d in sep:
    f=0.5*g(x,-d/2,s0)+0.5*g(x,d/2,s0); hm.append(h(f)); var.append(s0**2+d**2/4)
hm=np.array(hm);var=np.array(var)
ax[1].plot(sep,hm,'k-',label='$h$ of mixture (exact)')
ax[1].plot(sep,0.5*np.log2(2*np.pi*np.e*var),'r--',label='Gaussian with same variance')
ax[1].axhline(h(g(x,0,s0))+1,color='b',ls='-.',label='$h(N(0,0.5^2))+1$ bit')
ax[1].set_xlabel('peak separation $d$ ($\\sigma_0=0.5$)');ax[1].set_ylabel('differential entropy (bit)');ax[1].legend(fontsize=8,loc='lower right')
fig.tight_layout()
fs.save(fig,'ch20_more_entropy_variance',params=dict(s0=s0,sm=sm))
# --- 2: why log: Huffman vs entropy
import heapq
def huff(p):
    hp=[(pi,i,[i]) for i,pi in enumerate(p)];heapq.heapify(hp);L=np.zeros(len(p));c=len(p)
    while len(hp)>1:
        a=heapq.heappop(hp);b=heapq.heappop(hp)
        for i in a[2]+b[2]: L[i]+=1
        heapq.heappush(hp,(a[0]+b[0],c,a[2]+b[2]));c+=1
    return L
rng=np.random.default_rng(1);K=16;H=[];Lm=[]
for t in range(400):
    p=rng.dirichlet(np.ones(K)*rng.choice([0.1,0.3,1,3]));H.append(-np.sum(p[p>0]*np.log2(p[p>0])));Lm.append(np.sum(p*huff(p)))
H=np.array(H);Lm=np.array(Lm)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].plot(H,Lm,'k.',ms=3,label='random distributions, $K=16$');ax[0].plot([0,4],[0,4],'r--',label='$L=H$');ax[0].plot([0,4],[1,5],'b-.',label='$L=H+1$')
ax[0].set_xlabel('entropy $H(X)$ (bit)');ax[0].set_ylabel('mean number of yes/no questions $L$');ax[0].legend(fontsize=8)
ax1=ax[1]
M=2**np.arange(0,11)
ax1.plot(np.arange(11),np.log2(M)**1,'k-o',ms=3,label='$\\log_2M$ (additive)')
ax1.plot(np.arange(11),M/ M.max()*10,'r--s',ms=3,label='$M$ (rescaled, multiplicative)')
ax1.plot(np.arange(11),np.sqrt(M)/np.sqrt(M.max())*10,'b-.^',ms=3,label='$\\sqrt{M}$ (rescaled)')
ax1.set_xlabel('fair bits $n$, $M=2^n$ outcomes');ax1.set_ylabel('candidate uncertainty measure');ax1.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch20_more_whylog',params=dict(K=K))
# --- 3: conditioning
pxy=np.array([[0.45,0.02],[0.10,0.10],[0.25,0.08]]) # X rows (3 states), Y cols
px=pxy.sum(1);py=pxy.sum(0)
H2=lambda q: -np.sum(q[q>0]*np.log2(q[q>0]))
hc=[H2(pxy[i]/px[i]) for i in range(3)]
Hy=H2(py);Hyx=np.sum(px*np.array(hc))
fig,ax=plt.subplots(figsize=(5.2,3.3))
lab=['$x=1$','$x=2$','$x=3$','$H(Y|X)$\n(average)','$H(Y)$']
vals=hc+[Hyx,Hy];cols=['0.55']*3+['r','b']
ax.bar(range(5),vals,color=cols,edgecolor='k');ax.set_xticks(range(5));ax.set_xticklabels(lab,fontsize=8)
for i,v in enumerate(vals): ax.text(i,v+0.02,f'{v:.3f}',ha='center',fontsize=8)
ax.set_ylabel('entropy of $Y$ (bit)');ax.set_ylim(0,1.15)
fig.tight_layout()
fs.save(fig,'ch20_more_conditioning',params=dict(pxy=pxy.tolist()))
print('cond',hc,Hyx,Hy,px,py)
# --- 4: MI vs correlation
rho=np.linspace(0,0.999,200)
rng=np.random.default_rng(2);N=2_000_000
def mi_hist(X,Y,B=60):
    c,_,_=np.histogram2d(X,Y,bins=B);p=c/c.sum();pa=p.sum(1,keepdims=True);pb=p.sum(0,keepdims=True)
    m=p>0;return np.sum(p[m]*np.log2(p[m]/(pa@pb)[m]))-(B-1)**2/(2*N*np.log(2))
X=rng.standard_normal(N);Nz=rng.standard_normal(N)
rel={'$Y=X^2+\\eta$':lambda X,e:X**2+e,'$Y=\\sin(2\\pi X)+\\eta$':lambda X,e:np.sin(2*np.pi*X)+e,'$Y=X^3+\\eta$':lambda X,e:X**3+e,'$Y=X+\\eta$':lambda X,e:X+e}
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].plot(rho,-0.5*np.log2(1-rho**2),'k-');ax[0].set_xlabel('correlation coefficient $\\rho$');ax[0].set_ylabel('$I(X;Y)$ (bit), Gaussian pair');ax[0].set_ylim(0,4)
res={}
for (n,fn),c,m in zip(rel.items(),'rbcg','osd^'):
    for s in [0.05,0.1,0.2,0.4,0.8,1.6]:
        Y=fn(X,s*Nz);r=abs(np.corrcoef(X,Y)[0,1]);I=mi_hist(X,Y)
        ax[1].plot(r,I,c+m,ms=4,label=n if s==0.05 else None)
ax[1].plot(rho,-0.5*np.log2(1-rho**2),'k-',label='Gaussian pair');ax[1].set_xlim(0,1);ax[1].set_ylim(0,4);ax[1].set_xlabel('$|\\rho|$ measured on the samples');ax[1].set_ylabel('estimated $I(X;Y)$ (bit)');ax[1].legend(fontsize=7,loc='center left',bbox_to_anchor=(0.1,0.62))
fig.tight_layout()
fs.save(fig,'ch20_more_mi_vs_rho',params=dict(N=N,bins=60))
# --- 5: forward vs reverse KL
x=np.linspace(-10,10,4001);dx=x[1]-x[0]
P=0.5*g(x,-3,1)+0.5*g(x,3,1)
def kl(p,q): m=p>1e-300; return np.sum(p[m]*np.log(p[m]/np.maximum(q[m],1e-300)))*dx
fwd=minimize(lambda t:kl(P,g(x,t[0],np.exp(t[1]))),[0,1],method='Nelder-Mead').x
best=None
for m0 in [-3,3,0.5]:
    r=minimize(lambda t:kl(g(x,t[0],np.exp(t[1])),P),[m0,0],method='Nelder-Mead')
    if best is None or r.fun<best.fun: best=r
print('fwd',fwd[0],np.exp(fwd[1]),'rev',best.x[0],np.exp(best.x[1]))
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(x,P,'k-',label='$P$: two-peak truth')
ax.plot(x,g(x,fwd[0],np.exp(fwd[1])),'r--',label=f'$\\min D(P\\|Q)$: $\\sigma_Q={np.exp(fwd[1]):.2f}$')
ax.plot(x,g(x,best.x[0],np.exp(best.x[1])),'b-.',label=f'$\\min D(Q\\|P)$: $\\mu_Q={best.x[0]:.2f}$, $\\sigma_Q={np.exp(best.x[1]):.2f}$')
ax.set_xlim(-8,8);ax.set_xlabel('$x$');ax.set_ylabel('PDF');ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(0.5,1.28))
fig.tight_layout()
fs.save(fig,'ch20_more_kl_direction')
