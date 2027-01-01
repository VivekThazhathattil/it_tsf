"""Spatial filtering of a hot-wire of length l_w on the dissipation estimate eps=15 nu <(du/dx)^2> (Pope model spectrum)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import cumulative_trapezoid as ct
from pope2 import E_pope
eps=1.;nu=1.;L=300.; k=np.logspace(-5,1.2,20000); E=E_pope(k,eps,nu,L)
k1=np.logspace(-4,0.9,600)
def E11(q): m=k>=q; kk=k[m]; return np.trapezoid(E[m]/kk*(1-q**2/kk**2),kk)
e11=np.array([E11(q) for q in k1]); u2=np.trapezoid(e11,np.log(k1)*0+k1)  # int E11 dk1
Kt=np.trapezoid(E,k); print('int E11',u2,'(2/3)K',2*Kt/3)
ux2=np.trapezoid(k1**2*e11,k1); print('<ux^2>=',ux2,' eps/(15 nu)=',eps/15/nu,'ratio',15*nu*ux2/eps)
sinc2=lambda lw: (np.sinc(k1*lw/2/np.pi))**2
for lw in (0.5,1,2,4,8,16): print('l_w/eta',lw,'measured eps fraction',np.trapezoid(k1**2*e11*sinc2(lw),k1)/ux2)
lws=np.logspace(-1,1.5,40); frac=np.array([np.trapezoid(k1**2*e11*sinc2(l),k1)/ux2 for l in lws])

# wire perpendicular to the mean flow: filter acts on k2 = k sin(theta) cos(phi), sphere average of (1-mu^2) mu^2 sinc^2(k2 l/2)
mu=np.linspace(-1,1,401); ph=np.linspace(0,2*np.pi,201)[:-1]; MU,PH=np.meshgrid(mu,ph,indexing='ij'); W=(1-MU**2)*MU**2
kg=np.logspace(-4,0.9,400); Eg=E_pope(kg,eps,nu,L)
def frac_perp(lw):
    out=[]
    for q in kg:
        k2=q*np.sqrt(1-MU**2)*np.cos(PH); out.append(np.mean(np.trapezoid(W*np.sinc(k2*lw/2/np.pi)**2,mu,axis=0))/2)  # sphere average
    out=np.array(out); return np.trapezoid(kg**2*Eg*out,kg)/(2/15*np.trapezoid(kg**2*Eg,kg))
for lw in (0.5,1,2,4,8,16): print('perp wire l_w/eta',lw,'fraction',frac_perp(lw))
fperp=np.array([frac_perp(l) for l in lws])
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].loglog(k1,k1*e11,'k-',label=r'$k_1E_{11}$ (true)'); ax[0].loglog(k1,k1*e11*sinc2(4),'r--',label=r'filter $4\eta$ along $x$'); ax[0].loglog(k1,k1*e11*sinc2(1),'b-.',label=r'filter $\eta$ along $x$')
ax[0].set_xlabel(r'$k_1\eta$'); ax[0].set_ylabel(r'$k_1E_{11}$ (units $(\varepsilon\eta)^{2/3}$)'); ax[0].set_ylim(1e-6,10); ax[0].set_xlim(1e-3,8); ax[0].legend(fontsize=8,loc='lower left')
ax[1].semilogx(lws,fperp,'k-',label=r'wire perpendicular to the flow (real case)'); ax[1].semilogx(lws,frac,'r--',label=r'filter along the flow ($x$)'); ax[1].axhline(1,color='grey',ls=':',lw=0.8); ax[1].set_xlabel(r'wire length $\ell_w/\eta$'); ax[1].set_ylabel('fraction of dissipation measured'); ax[1].legend(fontsize=7,loc='lower left'); ax[1].set_ylim(0,1.05)
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more2_wire',params=dict(L_over_eta=L))
