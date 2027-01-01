import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
# model spectrum E(k)=C k^-5/3 exp(-5.2 (k eta)) (eta=1), box L/eta=Lr; per-mode variance and bits
Lr=600.;kmin=2*np.pi/Lr;C=1.5
k=np.arange(kmin,1.2,kmin/2)  # shells
dk=kmin/2
E=C*k**(-5/3)*np.exp(-5.2*k)
Nshell=4*np.pi*k**2*dk/kmin**3
e_mode=E*dk/Nshell            # energy per mode (both signs counted as modes)
var=2/3*e_mode                # variance per velocity component per mode (up to O(1))
urms2=2/3*np.sum(E*dk)
res=[]
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for rel,c,ls in [(1e-2,'k','-'),(1e-4,'r','--'),(1e-6,'b','-.')]:
    D2=(rel**2)*urms2
    b=3*np.maximum(0,0.5*np.log2(var/D2))*Nshell
    cum=np.cumsum(b);kD=k[np.where(var>D2)[0][-1]]
    ax[1].semilogx(k,cum/cum[-1],c=c,ls=ls,label=r'$\Delta/u_{rms}=10^{%d}$'%np.log10(rel))
    print(rel,'total bits',cum[-1],'kD',kD,'modes',Nshell[k<=kD].sum(),'k for 90%',k[np.searchsorted(cum/cum[-1],0.9)],'k for 50%',k[np.searchsorted(cum/cum[-1],0.5)])
ax[0].loglog(k,E,'k-');ax[0].loglog(k,C*k**(-5/3),'r--',label=r'$k^{-5/3}$');ax[0].set_xlabel(r'$k\eta$');ax[0].set_ylabel(r'$E(k)/(\epsilon^{2/3}\eta^{5/3})$');ax[0].legend()
ax[1].set_xlabel(r'cut-off $k_c\eta$');ax[1].set_ylabel('fraction of bits in $k<k_c$');ax[1].legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch24_more3_dof',params=dict(Lr=Lr))
Re=np.array([1e3,1e4,1e5]);print('N',Re**2.25,'bits/comp',0.5*np.log2(2*np.pi*np.e)+np.log2(100))
