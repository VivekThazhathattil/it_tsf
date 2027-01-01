from figstyle import *
ln2=np.log(2); ets=2*np.sqrt(np.sqrt(2)-1); S=0.094
e=np.linspace(0,3.2,600)
fig,ax=plt.subplots(1,2,figsize=(8.2,3.0))
a=ax[0]; a.plot(e,1/(1+(e*ets)**2/4)**2,'r-',label=r'constant $\nu_t$ (Schlichting)'); a.plot(e,np.exp(-ln2*e**2),'k--',label=r'Gaussian $2^{-\eta^2}$')
a.set_xlabel(r'$\eta=r/r_{1/2}$'); a.set_ylabel(r'$U/U_c$'); a.set_xlim(0,3.2); a.set_ylim(0,1); a.legend(fontsize=8)
g=np.exp(-ln2*e[1:]**2); nuhat=S*(1-g)/(4*ln2**2*e[1:]**2)   # nu_hat=-S G1 g/(eta g'), G1=(1-g)/(2 ln2)
b=ax[1]; b.plot(e[1:],nuhat,'k--',label=r'implied by Gaussian profile'); nc=S/(2*ets**2); b.plot([0,3.2],[nc,nc],'r-',label=r'constant $\hat\nu=%.3f$'%nc)
b.set_xlabel(r'$\eta=r/r_{1/2}$'); b.set_ylabel(r'$\nu_t/(U_c r_{1/2})$'); b.set_xlim(0,3.2); b.set_ylim(0,0.04); b.legend(fontsize=8)
print('nuhat(0)',S/(4*ln2),'const',nc,'S of schlichting at nuhat=.025',2*ets**2*0.025)
fig.tight_layout(); save(fig,'ch12_jet_nut',params=dict(S=S,model='Schlichting constant nu_t vs Gaussian'))
