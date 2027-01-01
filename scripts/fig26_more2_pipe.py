import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy.optimize import brentq
kap=0.40;B=5.5
Re=np.logspace(2.7,8,400)
def f_log(Re,kap=0.40,B=5.5):   # derived from log law integrated over pipe (no wake)
    g=lambda s: s-( (1/kap)*np.log(Re/s/(2*np.sqrt(8))*s*0+Re*(1/s)*0+1)*0 )
    out=[]
    for R in Re:
        # sqrt(8/f)=(1/kap)ln(R_tau)+B-1.5/kap ; R_tau=Re*sqrt(f/8)/2 ; unknown s=sqrt(f)
        F=lambda s: np.sqrt(8)/s-((1/kap)*np.log(R*s/(2*np.sqrt(8)))+B-1.5/kap)
        out.append(brentq(F,0.05,0.5)**2)
    return np.array(out)
f_pr=np.array([brentq(lambda s:1/s-(2.0*np.log10(R*s)-0.8),0.05,0.5)**2 for R in Re])
f_col=np.array([brentq(lambda s:1/s+2*np.log10(2.51/(R*s)),0.05,0.5)**2 for R in Re])
fl=f_log(Re); fb=0.316*Re**-0.25
for R in [1e4,1e5,1e6,1e7]:
    i=np.abs(Re-R).argmin(); print('Re',Re[i],'derived log',fl[i],'Prandtl fit',f_pr[i],'Colebrook',f_col[i],'Blasius',fb[i])
Rw=2e5; s=brentq(lambda s:1/s-(2.0*np.log10(Rw*s)-0.8),0.05,0.5); fw=s**2; print('Re 2e5 f',fw,'dp/L',fw*1000*4/(2*0.1),'utau',2*np.sqrt(fw/8),'nu/utau um',1e-6/(2*np.sqrt(fw/8))*1e6,'R+',0.05*2*np.sqrt(fw/8)/1e-6)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(Re[Re<2.3e3],64/Re[Re<2.3e3],'m:',label='laminar $64/\\mathrm{Re}$')
ax.loglog(Re[Re>3e3],f_pr[Re>3e3],'k-',label='Prandtl, $1/\\sqrt{f}=2\\log_{10}(\\mathrm{Re}\\sqrt{f})-0.8$')
ax.loglog(Re[Re>3e3],f_col[Re>3e3],'r--',label='Colebrook, smooth')
ax.loglog(Re[Re>3e3],fl[Re>3e3],'b-.',label='log law integrated, $\\kappa=0.40$, $B=5.5$')
ax.loglog(Re[(Re>3e3)&(Re<1e5)],fb[(Re>3e3)&(Re<1e5)],'g:',label='Blasius $0.316\\,\\mathrm{Re}^{-1/4}$')
ax.set_xlabel('$\\mathrm{Re}_D=U_bD/\\nu$'); ax.set_ylabel('Darcy friction factor $f$'); ax.legend(fontsize=7,loc='upper right')
fig.tight_layout(); figstyle.save(fig,'ch26_more2_pipe')
