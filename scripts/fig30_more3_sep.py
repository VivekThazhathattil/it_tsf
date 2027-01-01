"""ch30 more3: laminar (Blasius) versus 1/7-power turbulent profile: near-wall momentum."""
from figstyle import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def sh(s):
    f=solve_ivp(lambda t,y:[y[1],y[2],-0.5*y[0]*y[2]],[0,10],[0,0,s],dense_output=True,rtol=1e-10,atol=1e-12);return f
s=brentq(lambda s:sh(s).sol(10)[1]-1,0.2,0.5);f=sh(s).sol;print('f2(0)',s)
eta99=brentq(lambda e:f(e)[1]-0.99,2,8);print('eta99',eta99)
yd=np.logspace(-2.3,0,300);ul=np.array([f(min(e*eta99,10))[1] for e in yd]);ut=yd**(1/7)
for y in [0.01,0.05,0.2]: print(y,f(y*eta99)[1],y**(1/7),f(y*eta99)[1]**2,(y**(1/7))**2)
# thickness ratios by quadrature
yy=np.linspace(0,1,20001);ulin=np.array([f(min(e*eta99,10))[1] for e in yy]);
dl=np.trapezoid(1-ulin,yy);th=np.trapezoid(ulin*(1-ulin),yy);print('lam H (to delta99)',dl/th,'turb',(1/8)/(7/72))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(ul,yd,'k-',label='laminar (Blasius)');ax[0].plot(ut,yd,'r--',label='turbulent, 1/7 power law');ax[0].set_yscale('log')
ax[0].set_xlabel(r'$u/U_\infty$');ax[0].set_ylabel(r'$y/\delta_{99}$');ax[0].legend(fontsize=8,loc='lower right')
ax[1].plot(yd,ul**2,'k-',label='laminar');ax[1].plot(yd,ut**2,'r--',label='turbulent');ax[1].set_xscale('log')
ax[1].set_xlabel(r'$y/\delta_{99}$');ax[1].set_ylabel(r'$(u/U_\infty)^2=\Delta p_{\rm stop}/(\frac{1}{2}\rho U_\infty^2)$');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch30_more3_sep',params=dict(f2_0=s,eta99=eta99))
