import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat()
C=1.5;eps=1/1.5;nu=15/(400**2*eps);L=1.5;eta=(nu**3/eps)**.25;lam=np.sqrt(15*nu/eps);N=3200
k=np.logspace(-1.3,np.log10(3e3),2000)
E=C*eps**(2/3)*k**(-5/3)*(k*L/np.sqrt((k*L)**2+6.78))**(11/3)*np.exp(-5.2*(((k*eta)**4+0.4**4)**.25-0.4))
fig,ax=plt.subplots(figsize=(6.4,3.8))
ax.loglog(k,E,'k-')
ax.axvspan(N/3,3e3,color='0.88',lw=0);ax.text(1200,1e-6,'removed\nby 2/3\nrule',fontsize=8,ha='left',va='center')
marks=[(1/L,r'$1/L$','r','--','right',0.93),(1,r'$\kappa=1$ (box)','b','-.','left',0.86),(1/lam,r'$1/\lambda$','m',':','left',0.93),(1/eta,r'$1/\eta$','g','--','right',0.93),(N/3,r'$\kappa_{\max}=N/3$','c','-.','right',0.80)]
tr=ax.get_xaxis_transform()
for x,t,c,ls_,ha,yy in marks:
    ax.axvline(x,color=c,ls=ls_,lw=1.1)
    ax.text(x*(0.9 if ha=='right' else 1.1),yy,t,color=c,fontsize=8,ha=ha,va='top',transform=tr,bbox=dict(fc='w',ec='none',pad=0.5))
ax.set_xlim(0.05,3e3);ax.set_ylim(1e-10,1e1)
ax.set_xlabel(r'wavenumber $\kappa$ (rad m$^{-1}$)');ax.set_ylabel(r'$E(\kappa)$ (m$^3$ s$^{-2}$)')
ax.set_xticks([0.1,1,10,100,1000]);fig.tight_layout()
fig.savefig('figures/ch13_hit_scales.pdf',metadata={'Title':'ch13 scales of the Re_lambda=400 HIT design','Subject':'script: scripts/fig_audit_ch13_hit_scales.py; created '+now+'; params: Re_lambda=400,u1=1 m/s,L=1.5 m,N=3200,C=1.5, Pope model spectrum','Creator':'matplotlib'})
print(nu,eta,lam,1/lam,1/eta,N/3)
