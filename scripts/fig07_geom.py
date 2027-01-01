from figstyle import *
rng=np.random.default_rng(1);K=np.array([[2.,1.],[1.,2.]]);lam,U=np.linalg.eigh(K);lam,U=lam[::-1],U[:,::-1]
z=rng.multivariate_normal([0,0],K,400);t=np.linspace(0,2*np.pi,200)
fig,axs=plt.subplots(1,2,figsize=(6.4,3.2))
ax=axs[0];ax.plot(*z.T,'.',color='0.6',ms=3)
for r,ls in ((1,'-'),(2,'--')):
    e=U@np.diag(np.sqrt(lam))@np.array([r*np.cos(t),r*np.sin(t)]);ax.plot(*e,'r',ls=ls)
for i,c in enumerate('bk'):ax.annotate('',xy=U[:,i]*np.sqrt(lam[i])*2.0,xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.2))
ax.text(1.0,3.3,r'$\sqrt{\lambda_1}\,u_1$',color='b');ax.text(-2.9,2.4,r'$\sqrt{\lambda_2}\,u_2$',color='k')
ax.set_aspect('equal');ax.set_xlim(-5,5);ax.set_ylim(-5,5);ax.set_xlabel('$z_1$');ax.set_ylabel('$z_2$');ax.set_xticks([-4,-2,0,2,4]);ax.set_yticks([-4,-2,0,2,4])
w=(np.diag(lam**-.5)@U.T@z.T);ax=axs[1];ax.plot(*w,'.',color='0.6',ms=3)
for r,ls in ((1,'-'),(2,'--')):ax.plot(r*np.cos(t),r*np.sin(t),'r',ls=ls)
ax.set_aspect('equal');ax.set_xlim(-5,5);ax.set_ylim(-5,5);ax.set_xlabel(r'$\hat z_1/\sqrt{\lambda_1}$');ax.set_ylabel(r'$\hat z_2/\sqrt{\lambda_2}$');ax.set_xticks([-4,-2,0,2,4]);ax.set_yticks([-4,-2,0,2,4])
fig.tight_layout();save(fig,'ch07_whitening',params=dict(K=K.tolist(),seed=1))
print(np.cov(w))
