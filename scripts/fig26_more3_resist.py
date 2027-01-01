import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
sol=solve_ivp(lambda e,f:[f[1],f[2],-0.5*f[0]*f[2]],[0,12],[0,0,0.33206],dense_output=True,rtol=1e-10,atol=1e-12,max_step=0.02)
eta=np.linspace(0,12,1200);fp=sol.sol(eta)[1]
e99=eta[np.argmax(fp>=0.99)];print('eta99',e99)
yb=eta/e99;ub=fp          # Blasius vs y/delta99
yt=np.linspace(0,1,400);ut=yt**(1/7)
def th_d(y,u):
    m=y<=1;return np.trapezoid(u[m]*(1-u[m]),y[m]),np.trapezoid(1-u[m],y[m])
tb=th_d(yb,ub);tt=th_d(yt,ut);print('theta/delta blasius',tb[0],'H',tb[1]/tb[0],'1/7',tt[0],'H',tt[1]/tt[0])
for dp in (0.25,0.5,0.8):
    ucut=np.sqrt(1-(1-dp)) if False else np.sqrt(dp)   # speed whose KE equals dp*0.5 rho U^2 : u/U = sqrt(dp)
    yB=np.interp(ucut,ub,yb);yT=ucut**7
    # as fraction of theta-based length: compare in units of delta99 and absolute near-wall layer thickness
    print('rise coeff',dp,'u/U',ucut,'Blasius y/delta',yB,'1/7 y/delta',yT)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(ub,yb,'k-',label='laminar (Blasius)');ax[0].plot(ut,yt,'r--',label=r'turbulent $(y/\delta)^{1/7}$');ax[0].set_xlim(0,1.05);ax[0].set_ylim(0,1.1);ax[0].set_xlabel('$u/U_e$');ax[0].set_ylabel(r'$y/\delta$');ax[0].legend(fontsize=7)
dp=np.linspace(0.01,1,200);ax[1].plot(dp,[np.interp(np.sqrt(d),ub,yb) for d in dp],'k-',label='laminar');ax[1].plot(dp,dp**3.5,'r--',label='turbulent')
ax[1].set_xlabel(r'pressure rise $\Delta p/(\frac{1}{2}\rho U_e^2)$');ax[1].set_ylabel(r'stalled fraction of $\delta$');ax[1].legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch26_more3_resist',params={})
