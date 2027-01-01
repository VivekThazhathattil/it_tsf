import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
f=lambda x: x*(3-x)
a,m,b=1.0,1.8,2.6   # triangular fuzzy number
al=np.linspace(0,1,101); fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
xs=np.linspace(0.6,3.0,400); mu=np.clip(np.minimum((xs-a)/(m-a),(b-xs)/(b-m)),0,1)
ax[0].plot(xs,mu,'k-'); ax[0].set_xlabel('uncertain parameter $x$'); ax[0].set_ylabel(r'membership $\mu_x$')
lo,hi=[],[]
for t in al:
    L_=a+t*(m-a); H_=b-t*(b-m); g=np.linspace(L_,H_,2001); y=f(g); lo.append(y.min()); hi.append(y.max())
lo=np.array(lo);hi=np.array(hi)
ax[1].plot(lo,al,'r--'); ax[1].plot(hi,al,'b-.'); ax[1].set_xlabel('output $y=x(3-x)$'); ax[1].set_ylabel(r'membership $\mu_y$')
for t in (0,0.5,1): 
    i=int(t*100); ax[1].hlines(t,lo[i],hi[i],colors='g',linestyles='-',lw=2.2)
    ax[0].hlines(t,a+t*(m-a),b-t*(b-m),colors='g',lw=2.2)
fig.tight_layout(); fs.save(fig,'ch32_note_fuzzy',params=dict(a=a,m=m,b=b))
for t in (0,0.5,1): i=int(t*100); print('alpha',t,'x-cut',(a+t*(m-a),b-t*(b-m)),'y-cut',(round(lo[i],4),round(hi[i],4)))
