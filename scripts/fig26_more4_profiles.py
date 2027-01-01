import numpy as np, figstyle as fs
from scipy.integrate import quad
import matplotlib.pyplot as plt
P={'linear':(lambda e:e,1),'parabola':(lambda e:2*e-e**2,2),'cubic':(lambda e:1.5*e-0.5*e**3,1.5),'quartic':(lambda e:2*e-2*e**3+e**4,2),'sine':(lambda e:np.sin(np.pi*e/2),np.pi/2)}
ex=dict(cf=0.6641,ds=1.7208,th=0.6641,H=2.591)
print('exact',ex)
res={}
for n,(f,a) in P.items():
    b=quad(lambda e:f(e)*(1-f(e)),0,1)[0];d1=quad(lambda e:1-f(e),0,1)[0]
    dl=np.sqrt(2*a/b);cf=np.sqrt(2*a*b);ds=d1*dl;th=b*dl;res[n]=(a,b,d1,dl,cf,ds,th,d1/b)
    print('%-9s a=%.4f theta/delta=%.5f dstar/delta=%.4f delta/sqrt(nu x/U)=%.3f cf*sqrt(Re)=%.4f (%.1f%%) dstar=%.4f (%.1f%%) H=%.3f'%(n,a,b,d1,dl,cf,100*(cf/0.6641-1),ds,100*(ds/1.7208-1),d1/b))
# exact profile
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sol=lambda s:solve_ivp(lambda t,y:[y[1],y[2],-0.5*y[0]*y[2]],[0,10],[0,0,s],t_eval=np.linspace(0,10,2001),rtol=1e-10)
s0=brentq(lambda s:sol(s).y[1,-1]-1,0.3,0.36);S=sol(s0)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2));e=np.linspace(0,1,200)
for (n,(f,a)),c,ls in zip(P.items(),['k','r','b','c','m'],['-','--','-.',':',(0,(5,1,1,1,1,1))]):
    if n in ('linear','cubic','sine'): ax[0].plot(f(e),e,c=c,ls=ls,label=n)
ax[0].plot(np.interp(e*res['cubic'][3]*0+e*4.91,S.t,S.y[1]),e,'g-',lw=1,label='Blasius (exact)')
ax[0].set_xlabel('$u/U$');ax[0].set_ylabel(r'$y/\delta$ (exact: $y/\delta_{99}$)');ax[0].legend(fontsize=7)
names=list(P);errs=[100*(res[n][4]/0.6641-1) for n in names];errH=[100*(res[n][7]/2.591-1) for n in names]
xx=np.arange(len(names));ax[1].bar(xx-0.2,errs,0.4,color='k',label=r'$c_f\sqrt{\mathrm{Re}_x}$');ax[1].bar(xx+0.2,errH,0.4,color='r',label='$H$')
ax[1].set_xticks(xx);ax[1].set_xticklabels(names,fontsize=7);ax[1].set_ylabel('error vs Blasius (\\%)');ax[1].axhline(0,c='k',lw=0.5);ax[1].legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch26_more4_profiles')
