import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import quad
# turbulent 1/7 power-law layer: u/U=(y/delta)^(1/7); tau_w=0.0225 rho U^2 (nu/(U delta))^(1/4) (Blasius pipe law)
th=quad(lambda e:e**(1/7)*(1-e**(1/7)),0,1)[0];ds=quad(lambda e:1-e**(1/7),0,1)[0];print('theta/delta',th,7/72,'dstar/delta',ds,1/8,'H',ds/th)
k=(0.0225*(1/th))**(1);# d(theta)/dx = tau/(rho U^2): th*dδ/dx=0.0225 (nu/Uδ)^(1/4)
# delta^(1/4) d delta = (0.0225/th) (nu/U)^(1/4) dx -> (4/5) delta^(5/4) = (0.0225/th) (nu/U)^(1/4) x
c=((5/4)*0.0225/th)**(4/5);print('delta/x = %.4f Re^-0.2'%c)
cf=lambda Re:2*0.0225*(c*Re**0.8)**-0.25;print('cf coefficient',cf(1.0))
print('Re_x | lam: Re_d99 Re_dstar Re_theta | turb: Re_delta Re_dstar Re_theta Re_tau delta_t/delta_l')
for Rx in (1e5,5e5,1e6,1e7,1e8):
    l=(4.91*Rx**0.5,1.7208*Rx**0.5,0.6641*Rx**0.5);d=c*Rx**0.8;t=(d,ds*d,th*d,d*np.sqrt(cf(Rx)/2))
    print('%.0e'%Rx,'|','%.0f %.0f %.0f'%l,'|','%.0f %.0f %.0f %.0f'%t,'%.1f'%(d/(l[0])),'cf_t %.5f cf_l %.5f'%(cf(Rx),0.664/np.sqrt(Rx)*2/2 if False else 0.6641/np.sqrt(Rx)))
Rx=np.logspace(4,8,100);fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(Rx,0.6641*Rx**0.5,'k-',label=r'laminar $\mathrm{Re}_\theta$');ax.loglog(Rx,1.7208*Rx**0.5,'r--',label=r'laminar $\mathrm{Re}_{\delta^*}$')
ax.loglog(Rx,th*c*Rx**0.8,'b-.',label=r'turbulent $\mathrm{Re}_\theta$');ax.loglog(Rx,c*Rx**0.8*np.sqrt(cf(Rx)/2),'c:',label=r'turbulent $\mathrm{Re}_\tau=\delta u_\tau/\nu$')
ax.set_xlabel(r'$\mathrm{Re}_x=Ux/\nu$');ax.set_ylabel('boundary-layer Reynolds number');ax.legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch26_more4_reynolds')
