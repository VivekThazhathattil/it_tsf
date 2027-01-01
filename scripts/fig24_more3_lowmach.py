import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
g=1.4;M=np.linspace(1e-3,1,300)
rr=(1+(g-1)/2*M**2)**(1/(g-1))  # rho0/rho
pr=(1+(g-1)/2*M**2)**(g/(g-1))   # p0/p
cp=(pr-1)/(0.5*g*M**2)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(M,(rr-1)*100,'k-',label='exact (isentropic)');ax[0].plot(M,M**2/2*100,'r--',label=r'$M^2/2$');ax[0].set_xlabel(r'Mach number $M$');ax[0].set_ylabel(r'$(\rho_0-\rho)/\rho\ (\%)$');ax[0].legend()
ax[1].plot(M,cp,'k-',label=r'exact $(p_0-p)/(\frac{1}{2}\rho U^2)$');ax[1].plot(M,1+M**2/4,'r--',label=r'$1+M^2/4$');ax[1].set_xlabel(r'Mach number $M$');ax[1].set_ylabel(r'stagnation pressure coefficient');ax[1].legend()
for m in (0.03,0.1,0.3):
    i=np.argmin(abs(M-m));print(m,'drho %',(rr[i]-1)*100,'cp',cp[i])
print('M for 5% cp:',M[np.argmax(cp>1.05)],'M20',20/340.)
fig.tight_layout()
fs.save(fig,'ch24_more3_lowmach',params=dict(gamma=g))
