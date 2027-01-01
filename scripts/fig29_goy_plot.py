"""Plot GOY shell-model statistics from notes/ch29_goy.npz (produced by fig29_goy.py) for ch29."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
g=np.load('C:/Users/tvivek/it_tsf/notes/ch29_goy.npz'); kn=g['kn']; Pi=g['Pi']/2; Eh=g['Eh']; lo,hi=3,9
P=np.arange(1,9); z=np.array([-np.polyfit(np.log(kn[lo:hi]),np.log(g['S%d'%p][lo:hi]),1)[0] for p in P]); z3=z[2]
print('zeta_p',z,'zeta_3',z3,'ratios',z/z3)
fig,ax=plt.subplots(1,3,figsize=(12.6,3.4))
ax[0].plot(np.log2(kn),Pi,'k-o',ms=3); ax[0].set_xlabel(r'shell index $n$ ($k_n=2^n$)'); ax[0].set_ylabel(r'energy flux $\Pi_n$'); ax[0].text(.75,.45,'(a)',transform=ax[0].transAxes)
ax[0].axhline(2e-5*np.sum(kn**2*2*Eh),color='r',ls='--',lw=.8,label=r'dissipation $\nu\sum k_n^2|u_n|^2$'); ax[0].legend(loc='lower left',fontsize=8)
ax[1].semilogx(kn,Eh*kn**(2/3),'k-o',ms=3,label=r'$k_n^{5/3}E_n$, $E_n=|u_n|^2/(2k_n)$');
kk=kn[lo:hi]; ax[1].set_xlim(1,3e3); ax[1].set_ylim(0,0.14)
ax[1].set_xlabel('$k_n$'); ax[1].set_ylabel(r'compensated spectrum'); ax[1].legend(fontsize=8,loc='lower left'); ax[1].text(.85,.85,'(b)',transform=ax[1].transAxes)
pp=np.linspace(0,8,81); ax[2].plot(pp,pp/3,'k',label='K41'); ax[2].plot(pp,pp/9+2*(1-(2/3)**(pp/3)),'c:',lw=2,label='She-Leveque')
ax[2].plot(P,z/z3,'rs',ms=4,mfc='none',label=r'GOY, $\zeta_p/\zeta_3$'); ax[2].set_xlabel('$p$'); ax[2].set_ylabel(r'$\zeta_p$'); ax[2].legend(loc='upper left'); ax[2].text(.6,.07,'(c)',transform=ax[2].transAxes)
fs.save(fig,'ch29_goy',source_data=['notes/ch29_goy.npz'],params=dict(fit_shells=(lo,hi),N=16,eps_g=0.5,nu=2e-5))
