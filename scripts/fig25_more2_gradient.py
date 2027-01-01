import numpy as np, matplotlib.pyplot as plt, figstyle
rho=1.15;f=5e-5;dP=6000.;r0=40e3
r=np.linspace(2e3,300e3,600)
dpdr=dP*(r/r0**2)*(1+(r/r0)**2)**-1.5     # p=pinf-dP/sqrt(1+(r/r0)^2)
vg=dpdr/(rho*f); vc=np.sqrt(r*dpdr/rho); vgr=-f*r/2+np.sqrt((f*r/2)**2+r*dpdr/rho)
i=np.argmax(vgr); print('vmax grad',vgr[i],'at r km',r[i]/1e3,'vcyc',vc[i],'vgeo',vg[i], 'Ro',vgr[i]/(f*r[i]))
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(r/1e3,vgr,'k-',label='gradient wind'); ax[0].plot(r/1e3,vg,'r--',label='geostrophic'); ax[0].plot(r/1e3,vc,'b-.',label='cyclostrophic')
ax[0].set_ylim(0,120); ax[0].set_xlabel('radius $r$ (km)'); ax[0].set_ylabel('wind speed (m/s)'); ax[0].legend()
# tornado Rankine: vmax=70, rc=100 m
V=70.;rc=100.;rr=np.linspace(0,1000,500); v=np.where(rr<rc,V*rr/rc,V*rc/rr)
dp=np.zeros_like(rr)  # p(r)-p_inf, cyclostrophic+negligible Coriolis
inner=rr<rc; dp[inner]=-rho*V**2*(1-0.5*(rr[inner]/rc)**2); dp[~inner]=-0.5*rho*V**2*(rc/rr[~inner])**2
print('tornado dp centre Pa',dp[0],'Rossby',V/(1e-4*rc))
ax[1].plot(rr,dp/100,'k-',label='pressure deficit'); ax[1].set_xlabel('radius $r$ (m)'); ax[1].set_ylabel('$p-p_\\infty$ (hPa)')
a2=ax[1].twinx(); a2.plot(rr,v,'r--'); a2.set_ylabel('tangential speed (m/s)',color='r'); a2.tick_params(axis='y',colors='r')
ax[1].legend(loc='lower right')
fig.subplots_adjust(wspace=0.5)
figstyle.save(fig,'ch25_more2_gradient')
# Delta p of hurricane Rankine with Coriolis: integrate
V=50.;rc=40e3;rr=np.linspace(0,2000e3,200001);v=np.where(rr<rc,V*rr/rc,V*rc/rr); dpdr=rho*(v**2/np.maximum(rr,1)+f*v)
import scipy.integrate as si
dpc=si.trapezoid(dpdr[rr<=rc],rr[rr<=rc]); dpo=si.cumulative_trapezoid(dpdr,rr,initial=0)
cyc=si.trapezoid(rho*v[rr<=500e3]**2/np.maximum(rr[rr<=500e3],1),rr[rr<=500e3]); print('hurricane dp (0..500km) hPa total',dpo[rr<=500e3][-1]/100,'cyc part',cyc/100)
