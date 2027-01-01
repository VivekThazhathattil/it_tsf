import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import integrate
rng=np.random.default_rng(5);L2=np.log(2)
def D(p,q): m=p>0; return np.sum(p[m]*np.log2(p[m]/q[m]))
# A f-divergences, Pinsker
tv=[];dk=[];hl=[]
for _ in range(4000):
    a=rng.dirichlet(rng.choice([.3,1,5])*np.ones(4));b=rng.dirichlet(rng.choice([.3,1,5])*np.ones(4))
    dk.append(D(a,b));tv.append(0.5*np.abs(a-b).sum());hl.append(np.sqrt(0.5*np.sum((np.sqrt(a)-np.sqrt(b))**2)))
dk=np.array(dk);tv=np.array(tv);hl=np.array(hl)
d=np.linspace(0,6,300)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].plot(dk,tv,'k.',ms=2,label='random pairs on 4 symbols');ax[0].plot(d,np.minimum(1,np.sqrt(L2/2*d)),'r--',label="Pinsker: $\\sqrt{(\\ln2/2)\\,D}$")
ax[0].set_xlabel('$D(P\\|Q)$ (bit)');ax[0].set_ylabel('total variation $\\mathrm{TV}(P,Q)$');ax[0].legend(fontsize=8,loc='lower right');ax[0].set_xlim(0,6);ax[0].set_ylim(0,1.02)
ax[1].plot(tv,hl,'k.',ms=2,label='random pairs');t=np.linspace(0,1,100);ax[1].plot(t,np.sqrt(t),'r--',label='upper: $H=\\sqrt{\\mathrm{TV}}$');ax[1].plot(t,np.sqrt(1-np.sqrt(1-t**2)),'b-.',label='lower: $H^2=1-\\sqrt{1-\\mathrm{TV}^2}$')
ax[1].set_xlabel('$\\mathrm{TV}(P,Q)$');ax[1].set_ylabel('Hellinger distance $H(P,Q)$');ax[1].legend(fontsize=8,loc='upper left')
fig.tight_layout()
fs.save(fig,'ch20_more2_pinsker')
print('Pinsker violations',np.sum(tv>np.sqrt(L2/2*dk)+1e-12),'H<=sqrt(TV)?',np.all(hl**2<=tv+1e-12),'TV<=H sqrt(2-H2)?',np.all(tv<=hl*np.sqrt(1-hl**2/4*0)+1e-9) )
print('H^2<=TV',np.all(hl**2<=tv+1e-12),'TV<=H*sqrt(2-H^2)',np.all(tv<=hl*np.sqrt(2-hl**2)+1e-12))
p=np.array([.5,.5]);q=np.array([.6,.4])
print('Bern .5 vs .6: TV',.5*np.abs(p-q).sum(),'D bits',D(p,q),'Drev',D(q,p),'chi2',np.sum((p-q)**2/q),'H',np.sqrt(.5*np.sum((np.sqrt(p)-np.sqrt(q))**2)),'pinsker',np.sqrt(L2/2*D(p,q)))
p=np.array([.5,.5]);q=np.array([.9,.1]);print('.5 vs .9: TV',.5*np.abs(p-q).sum(),'D',D(p,q),'Drev',D(q,p),'chi2',np.sum((p-q)**2/q),'pinsker',np.sqrt(L2/2*D(p,q)))
# B thermodynamic: two-level system
x=np.logspace(-1.5,1.5,300) # kT/eps
Z=1+np.exp(-1/x);p1=np.exp(-1/x)/Z
H=-(p1*np.log2(p1)+(1-p1)*np.log2(1-p1))
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].semilogx(x,H,'k-');ax[0].axhline(1,color='r',ls='--');ax[0].set_xlabel('$k_BT/\\varepsilon$');ax[0].set_ylabel('Shannon entropy $H$ of the level (bit)')
ax[0].text(0.04,1.02,'1 bit',color='r',fontsize=9)
E=p1;Cv=np.gradient(E,x) # c/k_B = d<E>/d(kT)
ax[0].set_ylim(0,1.1)
ax[1].semilogx(x,Cv,'b-.');ax[1].set_xlabel('$k_BT/\\varepsilon$');ax[1].set_ylabel('heat capacity $C/k_B$')
fig.tight_layout()
fs.save(fig,'ch20_more2_twolevel')
print('max Cv',Cv.max(),'at',x[Cv.argmax()],'H at kT=eps',np.interp(1,x,H))
# C cross-entropy
s=np.linspace(0.3,3,300)
def ce(sq,sp=1.0): return (0.5*np.log2(2*np.pi*sq**2)+ (sp**2/(2*sq**2))*np.log2(np.e))
H0=0.5*np.log2(2*np.pi*np.e)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(s,ce(s),'k-',label='cross-entropy $H(P,Q)$');ax.axhline(H0,color='r',ls='--',label='$h(P)=2.05$ bit');ax.plot(s,ce(s)-H0,'b-.',label='$D(P\\|Q)=H(P,Q)-h(P)$')
ax.set_ylim(0,4);ax.set_xlabel('$\\sigma_Q/\\sigma_P$');ax.set_ylabel('bit per sample');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch20_more2_crossent')
print('h',H0,'ce at 0.5',ce(.5),'D',ce(.5)-H0,'ce at 2',ce(2),'D',ce(2)-H0,'ce at 1',ce(1))
# D mixture entropy
y=np.linspace(-14,14,8001)
def hmix(a):
    f=0.5*(np.exp(-(y-a)**2/2)+np.exp(-(y+a)**2/2))/np.sqrt(2*np.pi);m=f>1e-300
    return -np.trapezoid(np.where(m,f*np.log2(np.where(m,f,1)),0),y)
aa=np.linspace(0,6,121);hm=np.array([hmix(a) for a in aa]);h1=0.5*np.log2(2*np.pi*np.e)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(aa,hm,'k-',label='$h$(mixture)');ax.axhline(h1,color='r',ls='--',label='lower bound $\\sum\\lambda_ih_i$');ax.axhline(h1+1,color='b',ls='-.',label='upper bound $\\sum\\lambda_ih_i+H(\\lambda)$')
ax.set_xlabel('half-separation $a/\\sigma$');ax.set_ylabel('differential entropy (bit)');ax.legend(fontsize=8,loc='center right');ax.set_ylim(1.8,3.3)
fig.tight_layout()
fs.save(fig,'ch20_more2_mixture')
print('h mix a=0',hm[0],'a=1',np.interp(1,aa,hm),'a=2',np.interp(2,aa,hm),'a=3',np.interp(3,aa,hm),'a=6',hm[-1],'h1',h1)
# E concavity/convexity of I for BSC
hb=lambda t: -(t*np.log2(np.clip(t,1e-300,1))+(1-t)*np.log2(np.clip(1-t,1e-300,1)))
pp=np.linspace(0,1,201);dl=0.1
Ip=hb(pp*(1-dl)+(1-pp)*dl)-hb(dl)
de=np.linspace(0,0.5,201);
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].plot(pp,Ip,'k-');ax[0].plot([0.1,0.8],[np.interp(.1,pp,Ip),np.interp(.8,pp,Ip)],'r--o',ms=3);ax[0].set_xlabel('input probability $p=\\Pr(X=1)$');ax[0].set_ylabel('$I(X;Y)$ (bit), $\\delta=0.1$')
for pv,c,l in [(0.5,'k','-'),(0.3,'r','--'),(0.1,'b','-.')]:
    ax[1].plot(de,hb(pv*(1-de)+(1-pv)*de)-hb(de),c+l,label=f'$p={pv}$')
ax[1].plot([0.05,0.4],[hb(.5*.95+.5*.05)-hb(.05),hb(.5)-hb(.4)],'k:',marker='o',ms=3)
ax[1].set_xlabel('crossover probability $\\delta$');ax[1].set_ylabel('$I(X;Y)$ (bit)');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch20_more2_mi_convex')
f=lambda p,d: hb(p*(1-d)+(1-p)*d)-hb(d)
print('I(p=.5,d=.1)',f(.5,.1),'I(.1)',f(.1,.1),'I(.8)',f(.8,.1),'mid p=.45',f(.45,.1),'chord',.5*(f(.1,.1)+f(.8,.1)))
print('conv in d: p=.5 d=.05',f(.5,.05),'d=.4',f(.5,.4),'d=.225',f(.5,.225),'avg',.5*(f(.5,.05)+f(.5,.4)))
print('N2/O2 mix H bits',hb(0.78),'R*H',8.314*hb(.78)*np.log(2),'kBln2',1.380649e-23*np.log(2))
