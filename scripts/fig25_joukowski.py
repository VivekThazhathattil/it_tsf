import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
U=1.0; c=1.0; alpha=np.radians(8.0)
z0=-0.10+0.10j; a=abs(c-z0)           # circle through zeta=c (trailing edge)
th=np.linspace(0,2*np.pi,721)
def field(Gam,r,t):
    zeta=z0+r*np.exp(1j*t)
    w=U*(np.exp(-1j*alpha)*(zeta-z0)+a**2*np.exp(1j*alpha)/(zeta-z0))+Gam/(2j*np.pi)*np.log(zeta-z0)
    return zeta+c**2/zeta, w
# Kutta: dw/dzeta=0 at zeta=c
Gk=-(U*(np.exp(-1j*alpha)-a**2*np.exp(1j*alpha)/(c-z0)**2))*2j*np.pi*(c-z0)
print('Gamma_Kutta',Gk, 'expected',-4*np.pi*U*a*np.sin(alpha+np.arcsin(z0.imag/a)))
Gk=Gk.real
r=a*np.concatenate([[1.0],1+np.linspace(0,1,1)[1:]]); rr=a*(1+np.geomspace(1e-3,4,300)-1e-3*0)
R,T=np.meshgrid(rr,np.linspace(0,2*np.pi,721))
fig,ax=plt.subplots(1,2,figsize=(9,3.2))
for k,G in enumerate([0.0,Gk]):
    Z,W=field(G,R,T)
    psi=W.imag
    airfoil=field(G,a,th)[0]
    ax[k].contour(Z.real,Z.imag,psi,levels=np.linspace(-3,3,41),colors='b',linewidths=0.55,linestyles='solid')
    ax[k].fill(airfoil.real,airfoil.imag,color='0.85',ec='k',lw=0.8)
    ax[k].set_aspect('equal'); ax[k].set_xlim(-3,3); ax[k].set_ylim(-1.8,1.8); ax[k].set_xlabel('$x/c$')
    ax[k].text(0,1.5,[r'$\Gamma=0$: flow turns round the trailing edge',r'Kutta: $\Gamma=%.2f\,Uc$'%(-G/(U*c))][k],ha='center',fontsize=8,bbox=dict(fc='w',ec='none',pad=1))
ax[0].set_ylabel('$y/c$')
fs.save(fig,'ch25_joukowski',params=dict(alpha_deg=8,z0=str(z0)))
chord=(field(0,a,np.array([0.0]))[0].real[0]-field(0,a,np.array([np.pi]))[0].real[0]) if False else None
zz=field(0,a,th)[0]; print('chord',zz.real.max()-zz.real.min(),'max thickness',zz.imag.max()-zz.imag.min())
