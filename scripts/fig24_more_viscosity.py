from figstyle import *
T=np.linspace(260,400,200)
mu_air=1.716e-5*(T/273.15)**1.5*(273.15+110.4)/(T+110.4)          # Sutherland, constants quoted from memory
Tw=np.linspace(273.15,373.15,200); mu_w=2.414e-5*10**(247.8/(Tw-140))  # Vogel/Andrade-type fit, constants quoted from memory
rho_a=101325/(287.05*T)
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
ax[0].plot(T,mu_air*1e5,'k',label='air (Sutherland)'); ax[0].set_xlabel(r'$T$ (K)'); ax[0].set_ylabel(r'$\mu\ (10^{-5}$ Pa s)'); ax[0].set_ylim(1.6,2.55); ax[0].legend(loc='upper left')
ax[1].plot(Tw-273.15,mu_w*1e3,'r--',label='water (fit)'); ax[1].set_xlabel(r'$T$ ($^\circ$C)'); ax[1].set_ylabel(r'$\mu\ (10^{-3}$ Pa s)'); ax[1].legend()
ax[2].plot(T,mu_air/rho_a*1e5,'k',label='air, 1 atm'); ax[2].set_xlabel(r'$T$ (K)'); ax[2].set_ylabel(r'$\nu\ (10^{-5}$ m$^2$/s)'); ax[2].set_ylim(1.1,3.0); ax[2].legend(loc='upper left')
fig.tight_layout(); save(fig,'ch24_more_viscosity',source_data=['Sutherland law, Vogel-type water fit (constants quoted from memory)'])
print(mu_air[np.argmin(abs(T-293.15))],mu_w[np.argmin(abs(Tw-293.15))],mu_w[np.argmin(abs(Tw-273.15))],mu_w[-1])
i=np.argmin(abs(T-293.15)); print('nu air 20C',mu_air[i]/rho_a[i])
