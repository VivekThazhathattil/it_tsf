from figstyle import *
Re=np.logspace(4,9.5,300)
cfl=0.664/np.sqrt(Re); cft=0.0577*Re**-0.2
# check the 1/7-law constant: tau_w=0.0225 rho U^2 (nu/(U delta))^(1/4), theta=7/72 delta
c=(72/7*0.0225); dl=(5/4*c)**(4/5); cf_const=2*0.0225*dl**(-0.25); print('delta/x const',dl,'Cf const',cf_const,'CD const',1.25*cf_const)
CDl=1.328/np.sqrt(Re); CDt=0.072*Re**-0.2; CDtr=0.074*Re**-0.2-1742/Re   # Prandtl-Schlichting transition-corrected (constants quoted from memory)
ITTC=0.075/(np.log10(Re)-2)**2
fig,ax=plt.subplots(1,2,figsize=(6.9,3.0))
ax[0].loglog(Re,cfl,'k',label='laminar'); ax[0].loglog(Re,cft,'r--',label='turbulent (1/7 law)')
ax[0].axvspan(5e5,3e6,color='0.9'); ax[0].set_xlabel(r'$\mathrm{Re}_x=Ux/\nu$'); ax[0].set_ylabel(r'local $C_f=\tau_w/(\frac{1}{2}\rho U^2)$'); ax[0].legend(fontsize=8,loc='upper right'); ax[0].set_ylim(5e-4,1e-1)
ax[1].loglog(Re,CDl,'k',label='laminar'); ax[1].loglog(Re,CDt,'r--',label='turbulent (1/7 law)')
m=(Re>5e5)&(Re<1e7); ax[1].loglog(Re[m],CDtr[m],'b-.',label='transition-corrected'); ax[1].loglog(Re[Re>1e6],ITTC[Re>1e6],'g:',label='ITTC-57 line')
ax[1].set_xlabel(r'$\mathrm{Re}_L=UL/\nu$'); ax[1].set_ylabel(r'plate drag coefficient $C_D$'); ax[1].legend(fontsize=8,loc='upper right'); ax[1].set_ylim(5e-4,1e-1)
fig.tight_layout(); save(fig,'ch26_more_cf',params=dict(note='constants of transition-corrected and ITTC lines quoted from memory'))
f=lambda R:(1.328/np.sqrt(R),0.072*R**-0.2,0.074*R**-0.2-1742/R,0.075/(np.log10(R)-2)**2)
for R in [6.7e5,1e7,1.54e9]: print(R,f(R))
