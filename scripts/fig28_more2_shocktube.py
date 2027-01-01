"""Exact Riemann solution of the shock tube (Sod): rarefaction, contact and shock; gamma=1.4."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import brentq
g=1.4
def fK(p,rho,pK):
    A=2/((g+1)*rho); B=(g-1)/(g+1)*pK; cK=np.sqrt(g*pK/rho)
    if p>pK: return (p-pK)*np.sqrt(A/(p+B))
    return 2*cK/(g-1)*((p/pK)**((g-1)/(2*g))-1)
def solve(L,R):
    rl,ul,pl=L; rr,ur,pr=R
    ps=brentq(lambda p: fK(p,rl,pl)+fK(p,rr,pr)+ur-ul,1e-8,1e3); us=0.5*(ul+ur)+0.5*(fK(ps,rr,pr)-fK(ps,rl,pl)); return ps,us
def profile(L,R,x,t):
    rl,ul,pl=L; rr,ur,pr=R; ps,us=solve(L,R); cl=np.sqrt(g*pl/rl); out=np.zeros((3,len(x)))
    rsl=rl*(ps/pl)**(1/g); csl=cl*(ps/pl)**((g-1)/(2*g)); rsr=rr*((ps/pr+(g-1)/(g+1))/((g-1)/(g+1)*ps/pr+1))
    S=ur+np.sqrt(g*pr/rr)*np.sqrt((g+1)/(2*g)*ps/pr+(g-1)/(2*g)); head=ul-cl; tail=us-csl
    for i,xi in enumerate(x):
        s=xi/t
        if s<head: out[:,i]=L
        elif s<tail: u=2/(g+1)*(cl+s+(g-1)/2*ul); c=cl-(g-1)/2*(u-ul); out[:,i]=(rl*(c/cl)**(2/(g-1)),u,pl*(c/cl)**(2*g/(g-1)))
        elif s<us: out[:,i]=(rsl,us,ps)
        elif s<S: out[:,i]=(rsr,us,ps)
        else: out[:,i]=R
    return out,(ps,us,rsl,rsr,S,head,tail)
L=(1.,0.,1.); R=(0.125,0.,0.1); x=np.linspace(-0.5,0.5,2000); t=0.2
o,(ps,us,rsl,rsr,S,head,tail)=profile(L,R,x,t)
print('p*',ps,'u*',us,'rho*L',rsl,'rho*R',rsr,'shock speed',S,'head',head,'tail',tail)
# conservation check: RH across shock for mass: rho_R (S-0)=rho*R (S-u*)
print('mass flux check',R[0]*S,rsr*(S-us))
# strong tube: air 10 atm / 1 atm at 300 K
L2=(10.,0.,10.); R2=(1.,0.,1.); ps2,us2=solve(L2,R2); cr=np.sqrt(g*1/1.); 
print('10:1 tube p*',ps2,'u*',us2)
S2=0+np.sqrt(g*R2[2]/R2[0])*np.sqrt((g+1)/(2*g)*ps2/R2[2]+(g-1)/(2*g)); print('shock Mach',S2/np.sqrt(g*R2[2]/R2[0]),'u* in m/s (c_R=340)',us2/np.sqrt(g*R2[2]/R2[0])*340)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5))
ax[0].plot(x,o[0],'k-',label=r'$\rho$'); ax[0].plot(x,o[1],'r--',label=r'$u$'); ax[0].plot(x,o[2],'b-.',label=r'$p$')
ax[0].set_xlabel(r'$x/L$'); ax[0].set_ylabel(r'$\rho/\rho_L,\ u/\sqrt{p_L/\rho_L},\ p/p_L$'); ax[0].legend(fontsize=8,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=3)
tt=np.array([0,0.2])
for sp,ls,c,lab in ((head,'-','k','rarefaction head and tail'),(tail,'-','k',None),(us,'--','r','contact'),(S,'-.','b','shock')): ax[1].plot(sp*tt,tt,ls,color=c,label=lab)
ax[1].set_xlim(-0.4,0.4); ax[1].set_xlabel(r'$x/L$'); ax[1].set_ylabel(r'$t\,\sqrt{p_L/\rho_L}/L$'); ax[1].legend(fontsize=8,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
fig.subplots_adjust(wspace=0.28); fs.save(fig,'ch28_more2_shocktube',params=dict(gamma=g,left=L,right=R))
