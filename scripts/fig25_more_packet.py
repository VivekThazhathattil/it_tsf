from figstyle import *
g=9.81; T0=10; w0=2*np.pi/T0; k0=w0**2/g; sig=0.15*k0
k=np.linspace(k0-4*sig,k0+4*sig,801); A=np.exp(-(k-k0)**2/(2*sig**2)); w=np.sqrt(g*k)
x=np.linspace(0,6000,12001)
def eta(t): return (A[:,None]*np.cos(k[:,None]*(x[None]-800)-w[:,None]*t)).sum(0)*(k[1]-k[0])
cp=w0/k0; cg=cp/2; print('lam0',2*np.pi/k0,'cp',cp,'cg',cg)
fig,ax=plt.subplots(3,1,figsize=(6.2,4.4),sharex=True)
for a,t,c in zip(ax,[0,150,300],'krb'):
    e=eta(t); a.plot(x,e/np.abs(e).max()*1,color=c,lw=0.8)
    env=np.abs(__import__('scipy.signal',fromlist=['hilbert']).hilbert(e)); a.plot(x,env/np.abs(e).max(),'k--',lw=1.0)
    xe=x[np.argmax(env)]; print('t',t,'envelope peak at',xe,'speed',(xe-800)/t if t else 0)
    a.axvline(800+cg*t,color='r',ls=':'); a.set_ylabel(r'$\eta/\eta_{\max}$'); a.text(5900,0.55,rf'$t={t}$ s',ha='right',fontsize=8); a.set_ylim(-1.2,1.3)
ax[-1].set_xlabel(r'$x$ (m)'); ax[-1].set_xlim(0,6000); fig.tight_layout(); save(fig,'ch25_more_packet',params=dict(T0=T0,k0=k0,sigma_k=sig))
