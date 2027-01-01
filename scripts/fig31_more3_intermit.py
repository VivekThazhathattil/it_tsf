"""ch31 more3: entropy of an intermittent plume sensor (two-state Markov chain) against sampling rate."""
from figstyle import *
def h(p): p=np.clip(p,1e-300,1-1e-12);return -p*np.log2(p)-(1-p)*np.log2(1-p)
Ton=0.5;fs=np.logspace(np.log10(4),3,100)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for g,c,ls in zip([0.1,0.2,0.5],'krb',['-','--','-.']):
    a=1/(Ton*fs);b=g/(1-g)*a;rate=(g*h(a)+(1-g)*h(b))*fs;ax[1].plot(fs,rate,color=c,ls=ls,label=r'$\gamma=%.1f$ Markov'%g)
    ax[1].plot(fs,h(g)*fs,color=c,ls=ls,lw=0.6)
    for f in (10,100):
        a=1/(Ton*f);b=g/(1-g)*a;print(g,f,g*h(a)+(1-g)*h(b),(g*h(a)+(1-g)*h(b))*f,h(g))
ax[1].set_xscale('log');ax[1].set_yscale('log');ax[1].set_xlabel('sampling rate $f_s$ (Hz)');ax[1].set_ylabel('entropy rate (bits/s)');ax[1].set_ylim(bottom=0.4);ax[1].legend(fontsize=8,loc='lower right')
gg=np.linspace(0.001,0.999,300);ax[0].plot(gg,h(gg),'k-');ax[0].set_xlabel(r'intermittency factor $\gamma$');ax[0].set_ylabel(r'$h_b(\gamma)$  (bits)')
fig.tight_layout();save(fig,'ch31_more3_intermit',params=dict(Ton=Ton))
