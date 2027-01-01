"""Settling onset type from data: amplitude eq. dA/dt=mu A -/+ ... ; synthetic 'measurements' of A^2 and relaxation rate vs Re (Re_c=100 assumed)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
Rec=100.; rng=np.random.default_rng(3)
def rhs_sup(t,a,mu): return mu*a-a**3
def rhs_sub(t,a,mu): return mu*a+a**3-a**5
def run(rhs,mu,a0,T=400): return solve_ivp(rhs,[0,T],[a0],args=(mu,),rtol=1e-10,atol=1e-14,dense_output=True)
def rate(sol,a_end,tmax):  # fit ln|a-a_end| vs t on a window where the deviation is between 1e-1 and 1e-6 of its start
    t=np.linspace(0,tmax,4000); d=abs(sol.sol(t)[0]-a_end); ok=(d<0.1*d[0])&(d>1e-7*d[0]); p=np.polyfit(t[ok],np.log(d[ok]),1); return -p[0]
if __name__=='__main__':
    Re=np.array([60,70,80,90,94,106,110,120,130,140.]); mu=(Re-Rec)/Rec; sc=0.02  # time unit: 1/(Rec-scale), mu per unit time
    A2=[];rt=[]
    for m in mu:
        if m>0:
            s=run(rhs_sup,m,0.05*np.sqrt(m)+1e-3,T=60/m); a=np.sqrt(m); A2.append(s.sol(60/m)[0]**2); s2=run(rhs_sup,m,0.5*a+a,T=40/m); rt.append(rate(s2,a,40/m))
        else:
            A2.append(0.); s=run(rhs_sup,m,1e-2,T=20/abs(m)); t=np.linspace(0,20/abs(m),2000); y=s.sol(t)[0]; ok=y>1e-9*y[0]; rt.append(-np.polyfit(t[ok],np.log(y[ok]),1)[0])
    A2=np.array(A2); rt=np.array(rt); meas_A2=A2*(1+0.03*rng.standard_normal(len(A2))); meas_rt=rt*(1+0.03*rng.standard_normal(len(rt)))
    up=mu>0; dn=mu<0
    pA=np.polyfit(Re[up],meas_A2[up],1); Rec_A=-pA[1]/pA[0]
    pu=np.polyfit(Re[up],meas_rt[up],1); pd=np.polyfit(Re[dn],meas_rt[dn],1); Rec_u=-pu[1]/pu[0]; Rec_d=-pd[1]/pd[0]
    print('Rec from A^2 extrapolation',Rec_A,' from rate above',Rec_u,' from rate below',Rec_d,' slope ratio above/below',pu[0]/pd[0])
    print('exact rates mu>0:',rt[up]/(2*mu[up]),' mu<0:',rt[dn]/abs(mu[dn]))
    # subcritical: upper-branch amplitude and hysteresis
    Rs=np.linspace(70,110,41); ms=(Rs-Rec)/Rec; ms=ms*1.0
    # use mu scaled so that fold at mu=-1/4 -> Re=75 (mu=(Re-Rec)/Rec*... ) define mu_sub=(Re-Rec)/Rec*1.0 -> fold at Re=75
    up_branch=np.where(ms>=-0.25,(1+np.sqrt(np.maximum(1+4*ms,0)))/2,np.nan)
    lo_branch=np.where(ms>=-0.25,(1-np.sqrt(np.maximum(1+4*ms,0)))/2,np.nan)
    # ramp up and down simulation
    def ramp(order):
        a=1e-3 if order=='up' else 1.05; out=[]
        for m in ((Rs-Rec)/Rec)[::1 if order=='up' else -1]:
            s=run(rhs_sub,m,a,T=300); a=max(s.y[0,-1],1e-9); out.append(a**2)
            a=a+(1e-3 if a<1e-6 else 0)
        return np.array(out)
    Au=ramp('up'); Ad=ramp('down')[::-1]
    print('sub up jump at Re:',Rs[np.argmax(Au>0.3)],' down drop at Re:',Rs[np.argmax(Ad>0.3)]-0, 'fold at',Rec*(1-0.25))
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    Rf=np.linspace(Rec,140,50); ax[0].plot(Rf,(Rf-Rec)/Rec,'k-',label='supercritical: theory')
    ax[0].plot(Re[up],meas_A2[up],'ko',mfc='none',label='supercritical: "data"'); ax[0].plot(Rf,np.polyval(pA,Rf),'k:',lw=1)
    ax[0].plot(Rs[Au>1e-4],Au[Au>1e-4],'r^',ms=4,label='subcritical: increasing $\\mathrm{Re}$'); ax[0].plot(Rs[Ad>1e-4],Ad[Ad>1e-4],'bv',ms=4,label='subcritical: decreasing $\\mathrm{Re}$')
    ax[0].set_xlabel(r'Reynolds number $\mathrm{Re}$'); ax[0].set_ylabel(r'amplitude squared $A^2$ (scaled)'); ax[0].legend(fontsize=7.5,loc='upper left'); ax[0].set_ylim(-0.05,1.3)
    ax[1].plot(Re[up],meas_rt[up],'ko',mfc='none',label='above onset'); ax[1].plot(Re[dn],meas_rt[dn],'rs',mfc='none',label='below onset')
    Rr=np.linspace(Rec,140,10); ax[1].plot(Rr,np.polyval(pu,Rr),'k:',lw=1); Rl=np.linspace(60,Rec,10); ax[1].plot(Rl,np.polyval(pd,Rl),'r:',lw=1)
    ax[1].set_xlabel(r'Reynolds number $\mathrm{Re}$'); ax[1].set_ylabel(r'relaxation rate $r$ (scaled)'); ax[1].legend(fontsize=8,loc='upper center'); ax[1].set_ylim(0,0.9)
    ax[0].text(.93,.06,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch27_more4_onset',params=dict(Rec=Rec,noise=0.03,seed=3))
