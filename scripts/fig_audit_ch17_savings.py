import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.stats import norm
H=lambda q:-(q[q>0]*np.log2(q[q>0])).sum()
def ent(rho,w,L=6.0,K=16):
    """Exact entropies of (X,Y) rounded to bins of width w (edges at multiples of w), via Gauss-Legendre in y and normal cdfs in x."""
    e=np.arange(-L,L+w/2,w); n=len(e)-1; gx,gw=np.polynomial.legendre.leggauss(K); s=np.sqrt(1-rho**2); P=np.zeros((n,n))
    for j in range(n):
        yy=(e[j]+e[j+1])/2+gx*w/2; ww=gw*w/2
        P[:,j]=[np.sum(ww*norm.pdf(yy)*(norm.cdf((e[i+1]-rho*yy)/s)-norm.cdf((e[i]-rho*yy)/s))) for i in range(n)]
    return H(P.sum(1)),H(P)-H(P.sum(0))
rhos=np.array([0.1,0.3,0.5,0.7,0.8,0.9,0.95]); fig,ax=plt.subplots()
rr=np.linspace(0,0.99,200); ax.plot(rr,-0.5*np.log2(1-rr**2),'k-',label=r'formula $\frac{1}{2}\log_2\frac{1}{1-\rho^2}$')
for w,st,col,ls in ((0.5,'o','r','--'),(0.25,'s','b','-.')):
    out=[ent(r,w) for r in rhos]; sv=[a-b for a,b in out]
    ax.plot(rhos,sv,st,color=col,mfc='none',label=r'exact, bin width $%g\sigma$'%w)
    if w==0.5:
        for r,(a,b) in zip(rhos,out): print(w,r,round(a,3),round(b,3),round(a-b,3))
ax.set_xlabel(r'correlation coefficient $\rho$');ax.set_ylabel('bits saved per sample');ax.set_xlim(0,1);ax.set_ylim(0,2.6);ax.legend(loc='upper left')
fs.save(fig,'ch17_audit_sw_savings',params=dict(widths=[0.5,0.25],rhos=rhos.tolist(),L=6.0))
