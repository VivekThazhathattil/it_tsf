"""nb7 ch29/ch02/ch15: integral scale from spectrum, conditional average, Cauchy invariance, queue, staggered grid, ill-posedness."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy import integrate, stats
rng=np.random.default_rng(9)
# integral length from E(k)
L=1.0;u2=1.0;k=np.logspace(-3,3,40001);Eraw=(k*L)**4/(1+(k*L)**2)**(17/6);E=Eraw*1.5*u2/np.trapezoid(Eraw,k)
lint=np.pi/(2*u2)*np.trapezoid(E/k,k);print('l = pi/(2u2) int E/k',lint,' check tke',np.trapezoid(E,k))
# E11(k1)=int_{k1}^inf E/k (1-k1^2/k^2)dk
k1=np.logspace(-3,3,400);E11=np.array([np.trapezoid((E/k*(1-q**2/k**2))[k>=q],k[k>=q]) for q in k1])
print('int E11 dk1 (should be u2)',np.trapezoid(E11,k1),'E11(0)',E11[0],'int E/k',np.trapezoid(E/k,k))
r=np.linspace(0,30,3001);kk=np.linspace(0,200,100001)
E11f=np.interp(kk,k1,E11,right=0);R=np.array([np.trapezoid(E11f*np.cos(kk*q),kk) for q in r[::10]])/u2
rr=r[::10];Lr=np.trapezoid(R,rr);print('L11 direct int R dr',Lr,'pi E11(0)/(2u2)',np.pi*E11[0]/(2*u2),'ratio L11/l',Lr/lint)
fig,ax=plt.subplots(1,2,figsize=(7.4,3));ax[0].loglog(k,E,'k-',label='$E(k)$ (3D)');ax[0].loglog(k1,E11,'r--',label='$E_{11}(k_1)$');ax[0].set_xlim(1e-2,1e2);ax[0].set_ylim(1e-4,2);ax[0].set_xlabel('$kL$ or $k_1L$');ax[0].set_ylabel('spectrum $/\\,u^2L$');ax[0].legend(fontsize=8)
ax[1].plot(rr,R,'k-');ax[1].fill_between(rr,0,R,color='0.85');ax[1].axhline(0,color='k',lw=0.4);ax[1].set_xlim(0,8);ax[1].set_xlabel('$r/L$');ax[1].set_ylabel('$R_{11}(r)$');fig.tight_layout();fs.save(fig,'ch29_note_intscale')
# conditional average toy
rs=1.0;mu=0.25;A=0.;S2=0.25*np.log(10);M=400000;eps_r=np.exp(rng.normal(-S2/2,np.sqrt(S2),M));du=(eps_r*rs)**(1/3)*rng.standard_normal(M)
print('uncond <du^2>',np.mean(du**2),'<eps^(2/3)>',np.mean(eps_r**(2/3)),'theory exp(S2*(2/3)(-1/3)/2)',np.exp(S2*(2/3)*(-1/3)/2),'var eps',np.var(eps_r))
bins=np.logspace(-1.2,1.0,16);idx=np.digitize(eps_r,bins);ctr=[];cm=[]
for i in range(1,len(bins)):
    m=idx==i
    if m.sum()>200:ctr.append(eps_r[m].mean());cm.append(np.mean(du[m]**2))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(eps_r[:3000],du[:3000]**2,'.',color='0.7',ms=2,label='single realisations');ax.plot(ctr,cm,'ko',ms=4,label='binned $\\langle\\delta u^2|\\varepsilon_r\\rangle$');xx=np.logspace(-1,1,50);ax.plot(xx,xx**(2/3),'r--',label='$(\\varepsilon_rr)^{2/3}$');ax.axhline(np.mean(du**2),color='b',ls='-.',label='unconditional mean')
ax.set_xscale('log');ax.set_yscale('log');ax.set_ylim(1e-5,30);ax.set_xlabel('$\\varepsilon_r$ (with $r=1$)');ax.set_ylabel('$\\delta u^2$');ax.legend(fontsize=7.5,loc='lower right');fs.save(fig,'ch29_note_cond')
print('cond bins',np.round(ctr,3)[:4],np.round(cm,3)[:4],'zeta2 mu=.25',2/3+0.25*2/18)
# Cauchy chain
a=0.8;Ch=5.0*np.ones(100000);ks=[];grid=stats.cauchy
for n in range(101):
    if n in (0,5,20,50,100):ks.append((n,stats.kstest(Ch,'cauchy').statistic));
    Ch=a*Ch+(1-a)*rng.standard_cauchy(100000)
print('KS vs n (a=0.8)',ks)
xs=np.linspace(-10,10,400);fig,ax=plt.subplots(1,2,figsize=(7.4,3));ax[0].hist(Ch,bins=80,range=(-10,10),density=True,color='0.85',label='chain after 100 steps');ax[0].plot(xs,1/(np.pi*(1+xs**2)),'r--',label='Cauchy density');ax[0].set_xlabel('$x$');ax[0].set_ylabel('density');ax[0].legend(fontsize=7.5)
ax[1].semilogy([q[0] for q in ks],[q[1] for q in ks],'ko-',ms=3);ax[1].set_xlabel('step $n$');ax[1].set_ylabel('KS distance to Cauchy law');fig.tight_layout();fs.save(fig,'ch02_note_cauchy')
Cm=rng.standard_cauchy(10**6);Cn=(Cm-1/Cm)/2;print('Cauchy map: KS of image',stats.kstest(Cn,'cauchy').statistic)
# queue
p,q=0.3,0.5;lam=p*(1-q);mu=q*(1-p);rho=lam/mu;pi0=1-p/q;pis=[pi0]+[pi0*(p/mu)*rho**(n-1) for n in range(1,400)];L=sum(n*v for n,v in enumerate(pis));print('rho',rho,'pi0',pi0,'sum',sum(pis),'E[N]',L,'closed',p*(1-p)/(q-p))
N=2000000;n=0;cnt=np.zeros(30);a_=rng.random(N)<p;s_=rng.random(N)<q;
for t in range(N):
    if n>0 and s_[t]:n-=1
    if a_[t]:n+=1
    cnt[min(n,29)]+=1
print('sim pi0..3',cnt[:4]/N,'sim mean',(np.arange(30)*cnt).sum()/N,'theory pis',pis[:4])
# well-posedness Hadamard
for n_ in [1,5,10,20]:print('n',n_,'data size 1/n',1/n_,'solution at y=1 amplitude',np.sinh(n_)/n_**2)
# staggered
i=np.arange(0,16);pp=(-1.0)**i;h=1;cen=(pp[2:]-pp[:-2])/(2*h);stg=(pp[1:]-pp[:-1])/h;print('collocated 2h gradient',np.unique(cen),'staggered',np.unique(stg))
