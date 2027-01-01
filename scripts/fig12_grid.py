from figstyle import *
D1=1.0
fig,ax=plt.subplots(1,2,figsize=(8.2,3.0))
a=ax[0]
for r,c,ls in [(1.02,'r','-'),(1.05,'b','--'),(1.1,'k','-.'),(1.2,'m',':')]:
    n=np.arange(0,400); y=D1*(r**n-1)/(r-1); m=y<=1000; a.semilogy(n[m],y[m]+1e-0,c=c,ls=ls,label=r'$r=%.2f$ ($N=%d$)'%(r,int(np.ceil(np.log(1+1000*(r-1))/np.log(r)))))
a.axhspan(0.5,5,color='c',alpha=.12); a.axhspan(30,300,color='g',alpha=.12); a.text(60,0.8,'viscous sublayer',fontsize=7.5); a.text(2,60,'wall-function range',fontsize=7.5)
a.set_xlabel(r'wall-normal index $n$'); a.set_ylabel(r'$y_n^+$ (with $\Delta_1^+=1$)'); a.set_xlim(0,160); a.set_ylim(0.3,1000); a.legend(fontsize=8,loc='center right')
b=ax[1]
for r,c,ls in [(1.02,'r','-'),(1.05,'b','--'),(1.1,'k','-.'),(1.2,'m',':')]:
    n=np.arange(0,400); y=D1*(r**n-1)/(r-1); d=D1*r**n; m=(y<=1000)&(y>0); b.loglog(y[m],d[m],c=c,ls=ls,label=r'$r=%.2f$'%r)
yy=np.array([1,1000]); b.loglog(yy,0.1*yy+1,'g:',label=r'$\Delta^+\approx 0.1\,y^+$')
b.set_xlabel(r'$y^+$'); b.set_ylabel(r'local spacing $\Delta^+$'); b.legend(fontsize=8,loc='upper left'); b.set_xlim(1,1000)
fig.tight_layout(); save(fig,'ch12_grid_stretch',params=dict(delta_plus=1000,Delta1_plus=1))
