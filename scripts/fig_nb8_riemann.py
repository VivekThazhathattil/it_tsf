import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
Ns=2**np.arange(2,12)
def rules(f,a,b,N):
    x=np.linspace(a,b,N+1); h=(b-a)/N; y=f(x); m=f(0.5*(x[:-1]+x[1:]))
    return dict(left=h*y[:-1].sum(),mid=h*m.sum(),trap=h*(y.sum()-0.5*(y[0]+y[-1])),simpson=h/6*(y[:-1]+4*m+y[1:]).sum())
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3)); sty={'left':('k','-','o'),'mid':('r','--','s'),'trap':('b','-.','^'),'simpson':('c',':','d')}
for a_,(f,I,lab) in zip(ax,((np.sin,2.0,r'$\int_0^\pi\sin x\,dx=2$'),(np.sqrt,2/3,r'$\int_0^1\sqrt{x}\,dx=2/3$'))):
    A,B=(0,np.pi) if f is np.sin else (0,1)
    err={k:[] for k in sty}
    for N in Ns:
        r=rules(f,A,B,N)
        for k in sty: err[k].append(abs(r[k]-I))
    for k,(c,ls,m) in sty.items():
        e=np.array(err[k]); e=np.maximum(e,1e-16); a_.loglog(Ns,e,c+ls,marker=m,ms=3,label=k)
        sl=np.polyfit(np.log(Ns[:5]),np.log(e[:5]),1)[0]; print(lab,k,'slope(first 5 N)=%.2f'%sl,'err at N=1024: %.3e'%e[8])
    a_.set_xlabel('number of subintervals $N$'); a_.set_ylabel('absolute error'); a_.text(0.5,0.9,lab,transform=a_.transAxes,fontsize=9,ha='center') if f is np.sqrt else a_.text(0.04,0.1,lab,transform=a_.transAxes,fontsize=9)
ax[0].legend(fontsize=8,loc='upper right'); ax[0].set_ylim(1e-16,3)
fig.tight_layout(); fs.save(fig,'ch20_note_riemann',params=dict(Ns=Ns.tolist()))
