"""Exam problem: converging-diverging nozzle A/A*=1+x^2 with a normal shock in the diverging part (gamma=1.4)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import brentq
g=1.4
def AR(M): return (1/M)*((2/(g+1))*(1+(g-1)/2*M**2))**((g+1)/(2*(g-1)))
def Msup(a): return brentq(lambda M:AR(M)-a,1+1e-9,10)
def Msub(a): return brentq(lambda M:AR(M)-a,1e-6,1-1e-9)
def p_p0(M): return (1+(g-1)/2*M**2)**(-g/(g-1))
def shock(M1): 
    M2=np.sqrt((1+(g-1)/2*M1**2)/(g*M1**2-(g-1)/2)); pr=1+2*g/(g+1)*(M1**2-1)
    p02=((( (g+1)*M1**2/2)/(1+(g-1)/2*M1**2))**(g/(g-1)))*((2*g/(g+1)*M1**2-(g-1)/(g+1))**(-1/(g-1))); return M2,pr,p02
def solve(xs,Ae=2.0):
    a=1+xs**2; M1=Msup(a); M2,pr,p02=shock(M1); Astar2=1/p02; Me=Msub(Ae/Astar2); pe=p02*p_p0(Me); return M1,M2,pr,p02,Me,pe
if __name__=='__main__':
    xs=np.sqrt(0.5); M1,M2,pr,p02,Me,pe=solve(xs); print('M1',M1,'M2',M2,'p2/p1',pr,'p02/p01',p02,'Me',Me,'pe/p0',pe,'dsR',-np.log(p02)/(1))
    p0=500e3; T0=300.; At=10e-4; md=0.0404*p0*At/np.sqrt(T0); print('mdot',md,'pe',pe*p0,'p1/p0',p_p0(M1),'p2/p0',p_p0(M1)*pr,'Te',T0/(1+(g-1)/2*Me**2),'Ue',Me*np.sqrt(g*287*T0/(1+0.2*Me**2)))
    print('pb choke(subsonic)',p_p0(Msub(2.0)),'design sup',p_p0(Msup(2.0)),'shock at exit',p_p0(Msup(2.0))*shock(Msup(2.0))[1])
    x=np.linspace(-1,1,401); a=1+x**2; fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    ax[0].plot(x,[p_p0(Msub(v)) if v>1+1e-9 else 1 for v in a],'k-',label='all subsonic, choked at throat\n(subsonic branch)')
    # curves
    def curve(xs):
        M1,M2,pr,p02,Me,pe=solve(xs); y=np.empty_like(x); ast2=1/p02
        for i,(xx,v) in enumerate(zip(x,a)):
            if xx<=0: y[i]=p_p0(Msub(v)) if v>1+1e-9 else p_p0(1.)
            elif xx<=xs: y[i]=p_p0(Msup(v)) if v>1+1e-9 else p_p0(1.)
            else: y[i]=p02*p_p0(Msub(v/ast2))
        return y
    ax[0].cla()
    ax[0].plot(x,[p_p0(Msub(v)) if v>1+1e-9 else p_p0(1.) for v in a],'g:',label='no shock, subsonic')
    ax[0].plot(x,[p_p0(Msup(v)) if (v>1+1e-9 and xx>0) else (p_p0(Msub(v)) if v>1+1e-9 else p_p0(1.)) for xx,v in zip(x,a)],'k-',label='no shock, supersonic')
    for xs_,ls,c in ((0.4,'--','r'),(np.sqrt(0.5),'-.','b'),(0.9,(0,(5,1,1,1,1,1)),'m')): ax[0].plot(x,curve(xs_),c,ls=ls,label=r'$x_s=%.2f$'%xs_)
    ax[0].set_xlabel(r'axial position $x/L$'); ax[0].set_ylabel(r'$p/p_0$'); ax[0].legend(fontsize=6.5,loc='lower left')
    xx=np.linspace(0.01,0.999,80); ax[1].plot(xx,[solve(v)[5] for v in xx],'k-'); ax[1].plot([xs],[pe],'ro')
    ax[1].axhline(p_p0(Msup(2.0)),color='g',ls=':'); ax[1].axhline(p_p0(Msub(2.0)),color='b',ls='--')
    ax[1].set_xlabel(r'shock position $x_s/L$'); ax[1].set_ylabel(r'required back pressure $p_b/p_0$'); 
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch28_more3_nozzle',params=dict(gamma=g,Ae=2.0))
