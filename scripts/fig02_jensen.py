from figstyle import *
f=lambda x:0.25*x**2+0.15*x+0.1; df=lambda x:0.5*x+0.15
x1,x2,p1=0.6,3.4,0.6; xb=p1*x1+(1-p1)*x2; Ef=p1*f(x1)+(1-p1)*f(x2)
x=np.linspace(0,4,200); fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(x,f(x),'r-',label=r'$f(x)$ (convex)'); ax.plot([x1,x2],[f(x1),f(x2)],'k--',label='chord'); xt=np.linspace(0.8,3.6,10); ax.plot(xt,f(xb)+df(xb)*(xt-xb),'b-.',label='supporting line at $\\mathbb{E}X$')
ax.plot([x1,x2],[f(x1),f(x2)],'ko',ms=5); ax.plot(xb,Ef,'ks',ms=6); ax.plot(xb,f(xb),'rs',ms=6)
ax.plot([xb,xb],[0,Ef],'k:',lw=0.8); ax.annotate(r'$\mathbb{E}f(X)=\sum_i p_if(x_i)$',(xb,Ef),xytext=(0.2,2.4),arrowprops=dict(arrowstyle='->'))
ax.annotate(r'$f(\mathbb{E}X)$',(xb,f(xb)),xytext=(xb+0.7,f(xb)-0.6),arrowprops=dict(arrowstyle='->'),color='r')
ax.set_xticks([x1,xb,x2]); ax.set_xticklabels(['$x_1$',r'$\mathbb{E}X$','$x_2$']); ax.set_yticks([]); ax.set_xlim(0,4); ax.set_ylim(0,4.6); ax.set_ylabel('$f$'); ax.legend(loc='upper left')
save(fig,'ch02_jensen',params=dict(x1=x1,x2=x2,p1=p1))
