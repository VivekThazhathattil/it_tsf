import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
from scipy.optimize import brentq, minimize_scalar
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat();src='scripts/fig_audit_ch28_kh_wedge.py'
# (a) compressible Kelvin-Helmholtz growth rate, k=c=1: Re[a^2/sqrt(1-a^2)]=0, a=i s-M/2
F=lambda s,M:(lambda a:(a*a/np.sqrt(1-a*a)).real)(1j*s-M/2)
Ms=np.linspace(0.02,2*np.sqrt(2)-0.002,300);sg=[]
for M in Ms:
    ss=np.linspace(1e-4,M/2+1.5,4000);v=np.array([F(s,M) for s in ss]);i=np.where(v[:-1]*v[1:]<0)[0]
    sg.append(brentq(F,ss[i[0]],ss[i[0]+1],args=(M,)) if len(i) else np.nan)
fig,ax=plt.subplots(figsize=(6,3.6))
ax.plot(Ms,Ms/2,'k--',label=r'incompressible, $\sigma/kc=M/2$')
ax.plot(Ms,sg,'r-',label='compressible')
ax.axvline(2*np.sqrt(2),color='b',ls=':');ax.text(2*np.sqrt(2)-0.05,0.8,r'$M=2\sqrt{2}$',color='b',ha='right')
ax.set_xlim(0,3);ax.set_ylim(0,1.5);ax.set_xticks([0,1,2,2*np.sqrt(2)]);ax.set_xticklabels(['0','1','2',r'$2\sqrt{2}$'])
ax.set_xlabel(r'relative Mach number $M=\Delta U/c$');ax.set_ylabel(r'growth rate $\sigma/(kc)$');ax.legend(frameon=False,loc='upper left')
fig.tight_layout();fig.savefig('figures/ch28_audit_kh_growth.pdf',metadata={'Title':'ch28 compressible KH growth rate','Subject':'script: '+src+'; created '+now+'; params: equal sound speeds, 2D modes','Creator':'matplotlib'})
# (b) maximum wedge deflection angle vs Mach number, gamma=1.4
g=1.4
th=lambda b,M:np.arctan(2/np.tan(b)*(M*M*np.sin(b)**2-1)/(M*M*(g+np.cos(2*b))+2))
tm=lambda M:np.degrees(-minimize_scalar(lambda b:-th(b,M),bounds=(np.arcsin(1/M)+1e-6,np.pi/2),method='bounded').fun)
M=np.logspace(np.log10(1.05),2,200);T=[tm(m) for m in M]
Mc=brentq(lambda m:tm(m)-40,2,10)
fig,ax=plt.subplots(figsize=(6,3.6))
ax.semilogx(M,T,'k-')
ax.axhline(50,color='r',ls='--');ax.axhline(40,color='b',ls='-.');ax.axhline(45.58,color='k',ls=':')
ax.plot([Mc],[40],'bo');ax.text(Mc*1.08,36,r'$M_1\simeq%.2f$'%Mc,color='b')
ax.text(1.1,50.8,r'wedge $50^\circ$: always detached',color='r');ax.text(1.1,41,r'wedge $40^\circ$',color='b');ax.text(30,46.3,r'$45.6^\circ$',ha='left')
ax.set_xlim(1,100);ax.set_ylim(0,55);ax.set_yticks([0,10,20,30,40,50]);ax.set_xticks([1,2,5,10,100]);ax.set_xticklabels(['1','2','5','10','100'])
ax.set_xlabel(r'upstream Mach number $M_1$');ax.set_ylabel(r'$\theta_{\max}$ (degrees)')
fig.tight_layout();fig.savefig('figures/ch28_audit_wedge_thetamax.pdf',metadata={'Title':'ch28 maximum oblique-shock deflection angle','Subject':'script: '+src+'; created '+now+'; params: gamma=1.4','Creator':'matplotlib'})
print(Mc)
