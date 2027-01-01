import numpy as np, figstyle as fs, matplotlib.pyplot as plt
h=lambda p: 0 if p in(0,1) else -p*np.log2(p)-(1-p)*np.log2(1-p)
# (a) SW region, DSBS(p): X~Bern(1/2), Y=X xor Z, Z~Bern(p)
p=0.11; Hc=h(p); Hj=1+Hc
fig,ax=plt.subplots(figsize=(4.6,4.2))
pts=[(Hc,1.0),(1.0,Hc),(1.6,Hc),(1.6,1.6),(Hc,1.6)]
ax.fill(*zip(*pts),color='0.88')
ax.plot([Hc,1.0],[1.0,Hc],'k-',label=r'$R_1+R_2=H(X,Y)=1.5$')
ax.plot([Hc,Hc],[1.0,1.6],'r--',label=r'$R_1=H(X|Y)=0.5$')
ax.plot([1.0,1.6],[Hc,Hc],'b-.',label=r'$R_2=H(Y|X)=0.5$')
ax.plot([1,1.6],[1,1],'m:',label='separate coding: $(1,1)$ corner')
ax.plot([1,1],[1,1],'m:')
for (a_,b_,t) in [(1,Hc,'A'),(Hc,1,'B'),(0.75,0.75,'C')]: ax.plot(a_,b_,'ko',ms=4); ax.annotate(t,(a_,b_),xytext=(5,5),textcoords='offset points')
ax.plot(1,1,'ms',ms=5)
ax.set_xlim(0,1.6);ax.set_ylim(0,1.6);ax.set_xlabel(r'$R_1$ (bits per sample of $X$)');ax.set_ylabel(r'$R_2$ (bits per sample of $Y$)');ax.legend(loc='lower left',fontsize=7.5)
ax.set_aspect('equal')
fs.save(fig,'ch17_sw_region',params=dict(p=p,H_X_given_Y=Hc,H_XY=Hj))
print('SW',p,Hc,Hj)
# (b) probe example: X,Y Gaussian rho, uniform quantiser step s*sigma; savings vs rho
from scipy.stats import norm, multivariate_normal
def cond_ent(rho,step=0.5,L=6):
    edges=np.arange(-L,L+step,step); c=0.5*(edges[:-1]+edges[1:])
    # joint prob via bivariate normal cdf is slow; use density grid approx fine (step small relative)
    X,Y=np.meshgrid(c,c,indexing='ij')
    f=np.exp(-(X**2-2*rho*X*Y+Y**2)/(2*(1-rho**2)))/(2*np.pi*np.sqrt(1-rho**2))*step**2
    f/=f.sum(); px=f.sum(1); py=f.sum(0)
    Hxy=-(f[f>0]*np.log2(f[f>0])).sum(); Hy=-(py[py>0]*np.log2(py[py>0])).sum(); Hx=-(px[px>0]*np.log2(px[px>0])).sum()
    return Hx,Hxy-Hy
rhos=np.array([0,0.5,0.8,0.9,0.95]); out=[cond_ent(r) for r in rhos]
for r,(a,b) in zip(rhos,out): print('rho',r,'H(X)=%.3f H(X|Y)=%.3f save=%.3f theory=%.3f'%(a,b,a-b,-0.5*np.log2(1-r**2)))
rr=np.linspace(0,0.995,200); fig,ax=plt.subplots()
ax.plot(rr,-0.5*np.log2(1-rr**2),'k-',label=r'$\frac{1}{2}\log_2\frac{1}{1-\rho^2}$ (high resolution)')
ax.plot(rhos,[a-b for a,b in out],'ro',label=r'numerical, step $\sigma/2$')
ax.set_xlabel(r'correlation $\rho$ between probes');ax.set_ylabel('bits saved per sample');ax.legend()
fs.save(fig,'ch17_sw_savings',params=dict(step=0.5))
