"""ch31 more3: MTT integral model for a vertical buoyant outfall jet: dilution in uniform and stratified seawater."""
from figstyle import *
from scipy.integrate import solve_ivp
def mtt(Q0,M0,F0,N,zmax,al=0.1):
    f=lambda z,y:[2*al*np.sqrt(np.pi*max(y[1],1e-30)),y[2]*y[0]/max(y[1],1e-30),-N**2*y[0]]
    ev=lambda z,y:y[1]-1e-4*M0;ev.terminal=True;ev.direction=-1
    return solve_ivp(f,[0,zmax],[Q0,M0,F0],events=ev,dense_output=True,rtol=1e-9,atol=1e-14,max_step=zmax/3000)
d=0.2;U0=3.;g0=0.24;Q0=np.pi/4*d*d*U0;M0=Q0*U0;F0=g0*Q0;N=np.sqrt(9.81/1024*3/20)
su=mtt(Q0,M0,F0,0,40);sj=mtt(Q0,M0,0,0,40);ss=mtt(Q0,M0,F0,N,40)
z=np.linspace(0,40,801);print('lM',M0**.75/F0**.5,'N',N)
for zz in [5,10,20,30]: print(zz,su.sol(zz)[0]/Q0,sj.sol(zz)[0]/Q0)
zs=np.linspace(0,ss.t[-1],2000);Y=ss.sol(zs);i=np.argmax(Y[2]<0);print('zn',zs[i],'S',Y[0][i]/Q0,'ztop',ss.t[-1],'S top',Y[0][-1]/Q0)
for al in [0.08,0.12]:
    s=mtt(Q0,M0,F0,N,40,al=al);Z=np.linspace(0,s.t[-1],4000);y=s.sol(Z);j=np.argmax(y[2]<0);print(al,Z[j],y[0][j]/Q0,s.t[-1])
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(z,su.sol(z)[0]/Q0,'k-',label='buoyant jet, uniform ambient');ax.plot(z,sj.sol(z)[0]/Q0,'r--',label='momentum only ($F_0=0$)')
ax.axhline(100,color='b',ls='-.');ax.text(1,104,'$S=100$',color='b',fontsize=8);ax.axvline(20,color='g',ls=':')
ax.set_xlabel('height above port $z$ (m)');ax.set_ylabel(r'volume dilution $S=Q/Q_0$');ax.legend(fontsize=8,loc='upper left',bbox_to_anchor=(0,0.9));ax.set_ylim(0,170)
fig.tight_layout();save(fig,'ch31_more3_outfall',params=dict(d=d,U0=U0,g0=g0,alpha=0.1))
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(zs,Y[2]/F0,'k-',label=r'$F/F_0$');ax.plot(zs,Y[1]/Y[1].max(),'r--',label=r'$M/M_{\max}$');ax.plot(zs,Y[0]/Y[0].max(),'b-.',label=r'$Q/Q_{\max}$')
ax.axvline(zs[i],color='g',ls=':');ax.axhline(0,color='k',lw=0.5);ax.set_xlabel('height above port $z$ (m)');ax.set_ylabel('normalised flux');ax.legend(fontsize=8)
print('zM max',zs[np.argmax(Y[1])])
fig.tight_layout();save(fig,'ch31_more3_trap',params=dict(N=N,alpha=0.1))
