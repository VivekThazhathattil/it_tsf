"""nb7 ch20: geometric pmf, limsup envelopes, inverse-CDF sampling, random-phase process, misc numbers."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.special import hyp1f1
rng=np.random.default_rng(7)
# geometric
k=np.arange(1,16);fig,ax=plt.subplots(figsize=(5.2,3.3))
for p,s,c in [(0.5,'ko','k'),(0.2,'rs','r'),(1/6,'b^','b')]:
    ax.plot(k,(1-p)**(k-1)*p,s,ms=4,label=f'$p={p:.3g}$');ax.plot(k,(1-p)**(k-1)*p,c+'-',lw=0.6)
ax.set_xlabel('$k$ (trial of the first success)');ax.set_ylabel('$P(X=k)$');ax.legend();fs.save(fig,'ch20_note_geom',params=dict(p=[0.5,0.2,1/6]))
p=1/6;h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
print('geom p=1/6 mean',1/p,'var',(1-p)/p**2,'entropy bits',h(p)/p,'P(X>6)',(1-p)**6)
# limsup
N=2000;n=np.arange(1,N+1);a=(-1.0)**n*(1+1/n);sup=np.maximum.accumulate(a[::-1])[::-1];inf=np.minimum.accumulate(a[::-1])[::-1]
fig,ax=plt.subplots(figsize=(5.2,3.3));m=n<=40
ax.plot(n[m],a[m],'ko',ms=3,label='$a_n$');ax.plot(n[m],sup[m],'r--',label='$\\mathrm{sup}_{m\\geq n}a_m$');ax.plot(n[m],inf[m],'b-.',label='$\\mathrm{inf}_{m\\geq n}a_m$')
ax.axhline(1,color='g',ls=':',lw=0.8);ax.axhline(-1,color='g',ls=':',lw=0.8);ax.set_xlabel('$n$');ax.set_ylabel('value');ax.legend(loc='center right');fs.save(fig,'ch20_note_limsup')
print('sup at n=1,2,3,40',sup[[0,1,2,39]],'inf',inf[[0,1,2,39]])
# inverse cdf
u=rng.random(100000);x=-np.log(1-u);xc=np.tan(np.pi*(u-0.5))
print('exp mean var',x.mean(),x.var(),'cauchy quartiles',np.percentile(xc,[25,50,75]),'frac |c|>10',np.mean(abs(xc)>10),'theory',1-2/np.pi*np.arctan(10))
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1));t=np.linspace(0,5,200);ax[0].plot(t,1-np.exp(-t),'k-')
for uu,s in [(0.3,'r--'),(0.8,'b-.')]:
    xx=-np.log(1-uu);ax[0].plot([0,xx,xx],[uu,uu,0],s)
ax[0].set_xlabel('$x$');ax[0].set_ylabel('$F(x)=1-\\mathrm{e}^{-x}$')
ax[1].hist(x,bins=60,range=(0,6),density=True,color='0.8',label='samples $-\\ln(1-U)$');ax[1].plot(t,np.exp(-t),'r--',label='$\\mathrm{e}^{-x}$')
ax[1].set_xlabel('$x$');ax[1].set_ylabel('density');ax[1].legend();fig.tight_layout();fs.save(fig,'ch20_note_invcdf')
# confluent hypergeometric
from scipy import stats
b=stats.beta(2,3).rvs(10**6,random_state=1);print('1F1(2;5;1)',hyp1f1(2,5,1),'MC E e^X',np.exp(b).mean(),'1F1(2;5;-1)',hyp1f1(2,5,-1),np.exp(-b).mean())
# random-phase process
M=400000;w=0.7;n1=np.arange(0,31);lag=3
fig,ax=plt.subplots(figsize=(5.2,3.3))
for (s1,s2),st,lab in [((1,1),'ko','circular: $\\sigma_1^2=\\sigma_2^2=1$'),((2,.5),'rs','not circular: $\\sigma_1^2=2,\\sigma_2^2=0.5$')]:
    z1=np.sqrt(s1)*rng.standard_normal(M);z2=np.sqrt(s2)*rng.standard_normal(M)
    X=lambda n:z1*np.cos(w*n)-z2*np.sin(w*n)
    c=[np.mean(X(m+lag)*X(m)) for m in n1];ax.plot(n1,c,st,ms=3,label=lab)
    print(lab,'cov range',min(c),max(c))
ax.plot(n1,np.cos(w*lag)+0*n1,'b--',label='$\\cos(3\\omega)$');ax.set_xlabel('$n_2$ (with $n_1=n_2+3$)');ax.set_ylabel('$\\mathrm{Cov}(X_{n_1},X_{n_2})$');ax.legend(fontsize=7.5,loc='lower right');fs.save(fig,'ch20_note_circ',params=dict(omega=w,M=M))
print('cos(2.1)',np.cos(w*3),' var X_n for noncirc n=0,',2, ' n at wn=pi/2:',0.5)
# covariance sequence validity
for r in [0.4,0.5,0.8]:
    T=np.array([[1,r,0],[r,1,r],[0,r,1]]);print('rho',r,'min eig 3x3 Toeplitz',np.linalg.eigvalsh(T).min(),'min S',1-2*r)
# random constant periodogram
Y=0.8
for N in [100,1000]:print('N',N,'I_N(0)',N*Y**2,'I_N(0.5)',abs(np.sum(Y*np.exp(-0.5j*np.arange(N))))**2/N)
# thermo
R=8.314;dH=6010;T=273.15;dS=dH/T;print('dS molar',dS,'dS/R',dS/R,'exp',np.exp(dS/R),'k ln2',1.380649e-23*np.log(2))
dSB=R*(1.5*np.log(1000/300)+np.log(0.01));print('hot compressed minus cold',dSB,dSB/R)
cp=4186;print('water 2kg 300K vs 1kg 350K entropy rel 273K:',2*cp*np.log(300/273.15),1*cp*np.log(350/273.15))
