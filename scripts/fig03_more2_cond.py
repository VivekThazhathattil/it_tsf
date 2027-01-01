from figstyle import *
def h(e): e=np.clip(e,1e-12,1-1e-12); return -(e*np.log2(e)+(1-e)*np.log2(1-e))
# brute-force check of noisy XOR
import itertools
def Ixy_z(eps):
    P={}
    for x,y,n in itertools.product((0,1),(0,1),(0,1)):
        z=x^y^n; P[(x,y,z)]=0.25*(eps if n else 1-eps)
    Hz=lambda keys: -sum(sum(P[k] for k in P if all(k[i]==v[j] for j,i in enumerate(keys[0])))*0 for v in [])  # unused
    def Hm(idx):
        m={}
        for k,p in P.items(): m[tuple(k[i] for i in idx)]=m.get(tuple(k[i] for i in idx),0)+p
        return -sum(p*np.log2(p) for p in m.values() if p>0)
    return Hm((0,2))+Hm((1,2))-Hm((2,))-Hm((0,1,2))
print('check',Ixy_z(0.1),1-h(0.1),Ixy_z(0.0))
eps=np.linspace(0,0.5,200); s2=np.logspace(-2,1,200); rho=1/(1+s2); Ixy=-0.5*np.log2(1-rho**2)
print('s2=1',-0.5*np.log2(1-0.25),'s2=0.25',-0.5*np.log2(1-(1/1.25)**2))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(eps,np.zeros_like(eps),'k',label=r'$I(X;Y)$'); ax[0].plot(eps,1-h(eps),'r--',label=r'$I(X;Y|Z)=1-h_b(\epsilon)$'); ax[0].set_ylim(-0.05,1.05); ax[0].set_xlabel(r'flip probability $\epsilon$'); ax[0].set_ylabel('bits'); ax[0].legend(fontsize=7.5,loc='center right')
ax[1].semilogx(s2,Ixy,'k',label=r'$I(X;Y)$'); ax[1].semilogx(s2,np.zeros_like(s2),'r--',label=r'$I(X;Y|Z)$'); ax[1].set_xlabel(r'probe noise variance $s^2$'); ax[1].set_ylabel('bits'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch03_more2_cond')
