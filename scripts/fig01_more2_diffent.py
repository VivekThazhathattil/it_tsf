from figstyle import *
from scipy.integrate import quad
from scipy.special import gamma
s=1.0
pdfs={}
pdfs['Gaussian']=lambda x: np.exp(-x**2/2)/np.sqrt(2*np.pi)
b=1/np.sqrt(2); pdfs['Laplace']=lambda x: np.exp(-abs(x)/b)/(2*b)
beta=0.5  # stretched exponential exp(-(|x|/a)^beta), variance a^2 Gamma(5)/Gamma(1)... var = a^2 Gamma(3/beta)/Gamma(1/beta)
a=1/np.sqrt(gamma(3/beta)/gamma(1/beta)); Z=2*a*gamma(1/beta)/beta; pdfs['stretched']=lambda x: np.exp(-(abs(x)/a)**beta)/Z
res={}
for k,f in pdfs.items():
    m0=quad(f,-400,400,points=[0],limit=800)[0]; m2=quad(lambda x:x*x*f(x),-400,400,points=[0],limit=800)[0]
    m4=quad(lambda x:x**4*f(x),-400,400,points=[0],limit=800)[0]
    hh=quad(lambda x:-f(x)*np.log2(f(x)),-(12 if k=='Gaussian' else 400),(12 if k=='Gaussian' else 400),points=[0],limit=800)[0]; res[k]=hh; print(k,'norm',m0,'var',m2,'flat',m4/m2**2,'h',hh)
print('gauss formula',0.5*np.log2(2*np.pi*np.e),'laplace formula',np.log2(2*np.e*b))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9)); x=np.linspace(-8,8,801)
for (k,f),c,ls in zip(pdfs.items(),'krb',['-','--','-.']):
    ax[0].semilogy(x,f(x),color=c,ls=ls,label=k+rf' ($h={res[k]:.2f}$ bits)')
ax[0].set_ylim(1e-7,1); ax[0].set_xlabel(r'$u/\sigma$'); ax[0].set_ylabel(r'PDF of $u/\sigma$'); ax[0].legend(fontsize=7,loc='lower center')
res_bits=np.arange(0,9)
for (k,f),c,ls in zip(pdfs.items(),'krb',['-','--','-.']):
    Hq=[]
    for r in res_bits:
        d=2.0**(-r); edges=np.arange(-80*np.sqrt(1),80+d,d) if r<=6 else np.arange(-30,30+d,d)
        # probabilities via integration over bins (midpoint with fine refinement)
        xs=(edges[:-1]+edges[1:])/2; pr=np.array([quad(f,u,u+d)[0] for u in edges[:-1]]) if r<=5 else f(xs)*d
        pr=pr[pr>0]; pr/=pr.sum(); Hq.append(-(pr*np.log2(pr)).sum())
    ax[1].plot(res_bits,Hq,color=c,ls=ls,marker='o',ms=3,label=k)
    print(k,'Hq',np.round(Hq,3),'h+r',np.round(res[k]+res_bits,3))
ax[1].set_xlabel(r'resolution $\log_2(\sigma/\Delta)$ [bits]'); ax[1].set_ylabel(r'$H(u_\Delta)$ [bits]'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch01_more2_diffent',params=dict(beta=beta))
