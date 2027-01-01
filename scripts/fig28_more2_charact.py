"""Centred rarefaction (expansion of gas into vacuum): characteristics and profiles, gamma=1.4."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=1.4; c0=1.0; tip=2*c0/(g-1)
print('tip speed',tip,'x c0; air c0=347 m/s ->',tip*347)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5))
# x-t diagram: C- (u-c) straight rays x=s t, s in (-c0, tip); C+ (u+c) curves
def uc(s): u=2*(c0+s)/(g+1); c=c0-(g-1)*u/2; return u,c
for s in np.linspace(-c0,tip,12): ax[0].plot([0,1.0],[0,s*1.0],'r--',lw=0.9) if False else None
t=np.linspace(0,1,2); 
for s in np.linspace(-c0,tip*0.97,10): ax[0].plot(s*t,t,'r--',lw=0.9,label=r'C$_-$: $\mathrm{d}x/\mathrm{d}t=u-c$' if s==-c0 else None)
# C+ characteristics: dx/dt=u+c in the fan, x/t=s; ode: x'=u+c at s=x/t. Start from the line x=-c0 t? C+ comes from left undisturbed region at t0 with x0=-c0 t0... integrate from tail boundary.
from scipy.integrate import solve_ivp
for x0 in (-0.9,-0.6,-0.3,0.0):
    # characteristic starting at t=0 position x0<0 moves at +c0 until it meets tail x=-c0 t
    tm=-x0/(2*c0) if False else (-x0)/(2*c0)   # x0+c0 t = -c0 t -> t=-x0/(2c0)
    if x0>=0: continue
    xm=-c0*tm
    def f(t,x): s=np.clip(x[0]/t,-c0,tip); u,c=uc(s); return [u+c]
    sol=solve_ivp(f,[tm,1.0],[xm],rtol=1e-9,max_step=0.01); ax[0].plot([x0,xm],[0,tm],'b-',lw=0.9); ax[0].plot(sol.y[0],sol.t,'b-',lw=0.9,label=r'C$_+$: $\mathrm{d}x/\mathrm{d}t=u+c$' if x0==-0.9 else None)
ax[0].plot([-c0*t[0],-c0*t[1]],t,'k-',lw=1.6,label='tail $x=-c_0t$'); ax[0].plot(tip*t,t,'k-.',lw=1.6,label=r'front $x=2c_0t/(\gamma-1)$')
ax[0].set_xlim(-1.2,5.2); ax[0].set_ylim(0,1); ax[0].set_xlabel(r'$x/c_0\tau$'); ax[0].set_ylabel(r'$t/\tau$'); ax[0].legend(fontsize=7,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2)
s=np.linspace(-c0,tip,400); u,c=uc(s); rho=(c/c0)**(2/(g-1)); p=(c/c0)**(2*g/(g-1))
ax[1].plot(s,u/c0,'k-',label=r'$u/c_0$'); ax[1].plot(s,c/c0,'r--',label=r'$c/c_0$'); ax[1].plot(s,rho,'b-.',label=r'$\rho/\rho_0$'); ax[1].plot(s,p,'c:',label=r'$p/p_0$')
ax[1].set_xlabel(r'similarity variable $x/(c_0t)$'); ax[1].set_ylabel('flow variable'); ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.28); fs.save(fig,'ch28_more2_charact',params=dict(gamma=g))
print('check rho at s=0',((c0-(g-1)/(g+1)*c0)/c0)**(2/(g-1)), 'u(0)',uc(0)[0],'sonic point u=c at s=0? c(0)=',uc(0)[1])
