import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(30)
# ---- quadrant analysis on correlated Gaussian pair (synthetic) ----
rho=-0.45; N=1_000_000
z1=rng.standard_normal(N); z2=rng.standard_normal(N)
u=z1; v=rho*z1+np.sqrt(1-rho**2)*z2        # unit variances, corr rho
uv=u*v; tot=uv.mean(); print('corr',np.corrcoef(u,v)[0,1],'mean uv',tot)
def frac(H):
    s=np.sqrt(u**2+v**2)*0  # placeholder
    res=[]
    for q,(su,sv) in enumerate([(1,1),(-1,1),(-1,-1),(1,-1)],1):
        m=(np.sign(u)==su)&(np.sign(v)==sv)&(np.abs(uv)>=H*1.0*1.0)
        res.append((m.mean(),(uv*m).sum()/N/tot))
    return res
for H in [0,1,2,4]:
    print('H',H,[(round(a,3),round(b,3)) for a,b in frac(H)])
fig,ax=plt.subplots(1,2,figsize=(9,3.8))
idx=slice(0,6000); a=ax[0]
cols={1:'g',2:'r',3:'c',4:'b'}
q=np.where((u>0)&(v>0),1,np.where((u<0)&(v>0),2,np.where((u<0)&(v<0),3,4)))
for k in (1,2,3,4):
    m=(q[idx]==k); a.plot(u[idx][m],v[idx][m],'.',ms=2,color=cols[k],alpha=0.6)
th=np.linspace(-4,4,200); xx=np.linspace(-4,4,400)
for H in (2,):
    for s in (1,-1): a.plot(xx[xx*s>0],H/np.abs(xx[xx*s>0]),'k-',lw=0.8); a.plot(xx[xx*s>0],-H/np.abs(xx[xx*s>0]),'k-',lw=0.8)
a.axhline(0,color='k',lw=0.5);a.axvline(0,color='k',lw=0.5);a.set_xlim(-4,4);a.set_ylim(-4,4)
a.set_xlabel(r"$u^\prime/\sigma_u$");a.set_ylabel(r"$v^\prime/\sigma_v$")
for (x,y,t) in [(2.6,3.4,'Q1'),(-3.4,3.4,'Q2 ejection'),(-3.4,-3.7,'Q3'),(1.6,-3.7,'Q4 sweep')]: a.text(x,y,t,fontsize=8)
H=np.linspace(0,6,40); b=ax[1]
for k,ls,c in [(2,'-','r'),(4,'--','b'),(1,'-.','g'),(3,':','c')]:
    b.plot(H,[ (uv*((q==k)&(np.abs(uv)>=h))).sum()/N/tot for h in H],ls=ls,color=c,label='Q%d'%k)
b.axhline(0,color='k',lw=0.5);b.set_xlabel(r'hole size $H$ (threshold on $|u^\prime v^\prime|/\sigma_u\sigma_v$)');b.set_ylabel(r'contribution to $\overline{u^\prime v^\prime}$, fraction of total');b.legend()
fs.save(fig,'ch30_quadrant',params=dict(rho=rho,N=N,seed=30))
# ---- premultiplied spectra, Perry-Chong model ----
fig,ax=plt.subplots(figsize=(5.2,3.3))
k=np.logspace(-1,4,2000)  # k*delta
for yd,ls,c in [(0.003,'-','k'),(0.03,'--','r'),(0.3,'-.','b')]:
    ky=k*yd
    f=np.where(k<1,k,np.where(k<1/yd,1.0,(ky)**(-2/3)))
    ax.loglog(k,f,ls=ls,color=c,label=r'$y/\delta=%g$'%yd)
ax.set_ylim(1e-2,2);ax.set_xlim(0.1,1e4);ax.set_xlabel(r'$k_1\delta$');ax.set_ylabel(r'$k_1\Phi_{11}/(A_1u_\tau^2)$');ax.legend(loc='lower left')
fs.save(fig,'ch30_spectra_model',params=dict(model='Perry-Henbest-Chong piecewise'))
