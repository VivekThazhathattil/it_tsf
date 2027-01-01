"""ch31 more3: local power-law exponents of centreline velocity and buoyancy of a forced plume and the rise of a fountain (MTT, alpha=0.1)."""
from figstyle import *
from scipy.integrate import solve_ivp
def run(Q0,M0,F0,zmax,al=0.1):
    f=lambda z,y:[2*al*np.sqrt(np.pi*max(y[1],1e-30)),y[2]*y[0]/max(y[1],1e-30),0]
    ev=lambda z,y:y[1]-1e-6*M0;ev.terminal=True;ev.direction=-1
    return solve_ivp(f,[0,zmax],[Q0,M0,F0],events=ev,dense_output=True,rtol=1e-10,atol=1e-16,max_step=0.01)
Q0=0.01;s=run(Q0,1,1,300);z=np.logspace(-0.5,2.3,200);Q,M,F=s.sol(z);w=M/Q;gp=F/Q
sw=np.gradient(np.log(w),np.log(z));sg=np.gradient(np.log(gp),np.log(z))
print('slopes at z/lM=0.3,1,3,10,100',[(zz,np.interp(zz,z,sw),np.interp(zz,z,sg)) for zz in (0.5,1,3,10,100)])
sf=run(Q0,1,-1,50);zt=sf.t_events[0][0] if len(sf.t_events[0]) else sf.t[-1];print('fountain top/lM',zt,sf.t[-1],sf.status)
for q in (0.001,0.01,0.05):
    s2=run(q,1,-1,50);print(q,s2.t[-1],s2.sol(s2.t[-1])[1])
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(z,sw,'k-',label=r'$w\propto z^{p_w}$');ax.plot(z,sg,'r--',label=r"$g'\propto z^{p_g}$")
for v,c,ls in [(-1,'k',':'),(-1/3,'b','-.'),(-5/3,'b',':')]: ax.axhline(v,color=c,ls=ls,lw=0.6)
ax.set_xscale('log');ax.set_xlabel(r'$z/l_M$');ax.set_ylabel('local exponent $\\mathrm{d}\\ln/\\mathrm{d}\\ln z$');ax.legend(fontsize=8,loc='center right')
fig.tight_layout();save(fig,'ch31_more3_slopes',params=dict(Q0=Q0,alpha=0.1))
