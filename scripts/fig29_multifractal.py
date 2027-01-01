"""Scaling exponents zeta_p of intermittency models, singularity spectra, and a random multiplicative cascade (ch29)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
p=np.linspace(0,12,241)
z41=p/3; mu=0.25; zln=p/3-mu*p*(p-3)/18; DF=2.8; zb=p/3+(3-DF)*(1-p/3); zsl=p/9+2*(1-(2/3)**(p/3))
print('zeta_p table p=1..8 / 12')
for q in (1,2,3,4,5,6,8,12): print(q,[round(float(f(np.array(q,float))),3) for f in (lambda x:x/3,lambda x:x/3-mu*x*(x-3)/18,lambda x:x/3+(3-DF)*(1-x/3),lambda x:x/9+2*(1-(2/3)**(x/3)))])
# max of lognormal zeta_p
pm=3*(1+1/(2*mu))*1/1.0; print('lognormal zeta_p max at p=',(1/3+3*mu/18)/(2*mu/18)) 
fig,ax=plt.subplots(1,2,figsize=(9.6,3.6))
ax[0].plot(p,z41,'k',label='K41');ax[0].plot(p,zb,'r--',label=r'$\beta$-model, $D=2.8$');ax[0].plot(p,zln,'b-.',label=r'log-normal, $\mu=0.25$');ax[0].plot(p,zsl,'c:',lw=2,label='She-Leveque')
pe=np.arange(1,7); ze=np.array([0.37,0.70,1.00,1.28,1.54,1.78]); ax[0].plot(pe,ze,'ms',ms=4,mfc='none',label='laboratory (typical)')
ax[0].set_xlabel('$p$');ax[0].set_ylabel(r'$\zeta_p$');ax[0].legend(loc='upper left');ax[0].set_xlim(0,12);ax[0].set_ylim(0,4.2);ax[0].text(.6,.07,'(a)',transform=ax[0].transAxes)
h=np.linspace(0.05,0.8,500)
def Dh(z): return np.array([np.min(pp*hh-z(pp)+3) for hh in h for pp in [None]]) if False else None
pp=np.linspace(-6,40,4000)
def leg(zf): return np.array([np.min(pp*hh-zf(pp)+3) for hh in h])
ax[1].plot(h,leg(lambda x:x/3-mu*x*(x-3)/18),'b-.',label='log-normal');ax[1].plot(h[h>=1/9],leg(lambda x:x/9+2*(1-(2/3)**(x/3)))[h>=1/9],'c:',lw=2,label='She-Leveque')  # exact D(h) ends at h=1/9 (D=1); smaller h is a truncation artefact of finite p-range;ax[1].plot([1/3],[3],'ko',label='K41 ($h=1/3$, $D=3$)')
ax[1].axhline(0,color='0.6',lw=.6);ax[1].set_ylim(-1,3.3);ax[1].set_xlim(0,0.8);ax[1].set_xlabel('local Hölder exponent $h$');ax[1].set_ylabel('$D(h)$ (fractal dimension)');ax[1].legend(loc='lower center');ax[1].text(.03,.07,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch29_zeta',params=dict(mu=mu,D=DF))
hSL=h[np.argmax(leg(lambda x:x/9+2*(1-(2/3)**(x/3)))>-1e-9)]
print('SL min h ~', 1/9, ' (D(h)=0 at h=1/9)')
# --- random lognormal cascade
rng=np.random.default_rng(7); nlev=14; sig2=mu*np.log(2); Nn=2**nlev
eps=np.ones(1); fields=[]
for l in range(nlev):
    W=np.exp(np.sqrt(sig2)*rng.standard_normal(2*len(eps))-sig2/2); eps=np.repeat(eps,2)*W
print('mean eps',eps.mean(),'max/mean',eps.max()/eps.mean())
# many realisations for moment statistics
R=40; qs=[0.5,1,2,3,4]
sc=np.arange(1,nlev+1)  # level l: r/L=2^-l
mom={q:np.zeros(nlev) for q in qs}; Fl=np.zeros(nlev)
for rr in range(R):
    e=np.ones(1)
    for l in range(nlev):
        W=np.exp(np.sqrt(sig2)*rng.standard_normal(2*len(e))-sig2/2); e=np.repeat(e,2)*W
        for q in qs: mom[q][l]+=np.mean(e**q)/R
tau={q:np.polyfit(sc[3:].astype(float), np.log2(mom[q][3:]),1)[0] for q in qs}
print('measured <eps_r^q> ~ (L/r)^{mu q(q-1)/2}: slope vs theory'); [print(q,round(tau[q],3),round(mu*q*(q-1)/2,3)) for q in qs]
# synthetic increments du_r = (eps_r r)^{1/3} xi, flatness and PDFs at 3 scales
fig,ax=plt.subplots(1,3,figsize=(13.2,3.5))
x=np.arange(Nn)/Nn; ax[0].plot(x,eps/eps.mean(),'k',lw=.5);ax[0].set_xlabel('$x/L$');ax[0].set_ylabel(r'$\varepsilon(x)/\langle\varepsilon\rangle$');ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes)
cols={4:('k','-'),8:('r','--'),12:('b','-.')}
for l,(c,ls) in cols.items():
    n=2**(nlev-l); er=eps.reshape(-1,n).mean(1); ratio=1/2.**l
    # use 40 realisations pooled
    pool=[]
    for rr in range(30):
        e=np.ones(1)
        for ll in range(l):
            W=np.exp(np.sqrt(sig2)*rng.standard_normal(2*len(e))-sig2/2); e=np.repeat(e,2)*W
        pool.append((e*ratio)**(1/3)*rng.standard_normal(len(e)))
    d=np.concatenate(pool); d/=d.std(); hh,be=np.histogram(d,bins=np.linspace(-14,14,57),density=True); bc=0.5*(be[1:]+be[:-1])
    ax[1].semilogy(bc,hh,color=c,ls=ls,label=r'$r/L=2^{-%d}$, $F=%.1f$'%(l,np.mean(d**4)))
ax[1].semilogy(bc,np.exp(-bc**2/2)/np.sqrt(2*np.pi),color='0.6',lw=.8,label='Gaussian');ax[1].set_ylim(1e-7,1);ax[1].set_xlim(-14,14);ax[1].set_xlabel(r'$\delta u_r/\sigma_r$');ax[1].set_ylabel('PDF');ax[1].legend(fontsize=7,loc='upper right');ax[1].text(.03,.07,'(b)',transform=ax[1].transAxes)
Ls=np.arange(1,nlev+1); F=3*mom[4/3 if False else 1][0:0].sum() if False else None
# flatness from exact moments of cascade: F = 3 <e^{2/3}...>: measured via mom of e^{2/3}, e^{4/3}
mm={q:np.zeros(nlev) for q in (2/3,4/3)}
for rr in range(R):
    e=np.ones(1)
    for l in range(nlev):
        W=np.exp(np.sqrt(sig2)*rng.standard_normal(2*len(e))-sig2/2); e=np.repeat(e,2)*W
        for q in mm: mm[q][l]+=np.mean(e**q)/R
Fm=3*mm[4/3]/mm[2/3]**2
ax[2].loglog(2.**-Ls,Fm,'ko',ms=3,label='cascade simulation');ax[2].loglog(2.**-Ls,3*(2.**Ls)**(4*mu/9),'r--',label=r'$3\,(L/r)^{4\mu/9}$')
ax[2].set_xlabel('$r/L$');ax[2].set_ylabel('flatness $F(r)$');ax[2].legend();ax[2].text(.03,.07,'(c)',transform=ax[2].transAxes)
fig.subplots_adjust(wspace=0.35)
fs.save(fig,'ch29_cascade',params=dict(mu=mu,levels=nlev,realisations=R,seed=7))
print('F at r/L=2^-4,-8,-12',Fm[3],Fm[7],Fm[11])
