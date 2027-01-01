import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
D=lambda p,q:(p*np.log2(p/q)).sum(-1)
def js(p,q):m=(p+q)/2;return .5*D(p,m)+.5*D(q,m)
rng=np.random.default_rng(4);M=200000
P,Q,R=(rng.dirichlet(np.ones(3)*.5,M) for _ in range(3))
lhs=D(P,R);rhs=D(P,Q)+D(Q,R);v=lhs>rhs+1e-12
print('KL triangle violated in',v.mean());print('symmetry D(P||Q)!=D(Q||P) typical ratio median',np.median(D(P,Q)/D(Q,P)))
sj=lambda p,q:np.sqrt(js(p,q));print('sqrt(JS) triangle worst slack',(sj(P,R)-sj(P,Q)-sj(Q,R)).max(),'JS itself violated',(js(P,R)>js(P,Q)+js(Q,R)).mean())
H=lambda p,q:np.sqrt(.5*((np.sqrt(p)-np.sqrt(q))**2).sum(-1));print('Hellinger worst slack',(H(P,R)-H(P,Q)-H(Q,R)).max())
tv=lambda p,q:.5*np.abs(p-q).sum(-1);print('TV worst slack',(tv(P,R)-tv(P,Q)-tv(Q,R)).max())
# explicit binary counterexample
for t in ((.5,.5),):
    p=np.array([.5,.5]);r=np.array([.99,.01]);
    for qa in np.linspace(.5,.99,50):
        q=np.array([qa,1-qa]);
        if D(p,r)>D(p,q)+D(q,r)+1e-9 and False:pass
    q=np.array([.8,.2]);print('P',p,'Q',q,'R',r,'D(P||R)',D(p,r),'D(P||Q)',D(p,q),'D(Q||R)',D(q,r),'sum',D(p,q)+D(q,r),'D(R||P)',D(r,p),'D(Q||P)',D(q,p))
    p2=np.array([.9,.1]);q2=np.array([.5,.5]);r2=np.array([.1,.9]);print('second triple D(P||R)',D(p2,r2),'D(P||Q)+D(Q||R)',D(p2,q2)+D(q2,r2))
    p3=np.array([.99,.01]);r3=np.array([.01,.99]);q3=np.array([.5,.5]);print('third D(P||R)',D(p3,r3),'via Q',D(p3,q3)+D(q3,r3))
# search for violating binary triple with nice numbers
best=None
for a in (.5,.6,.7,.8,.9,.95,.99):
    for b in (.1,.2,.3,.4,.5,.6,.7,.8,.9):
        for c in (.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99):
            p=np.array([a,1-a]);q=np.array([b,1-b]);r=np.array([c,1-c]);g=D(p,r)-D(p,q)-D(q,r)
            if best is None or g>best[0]:best=(g,a,b,c)
print('best binary violation',best)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.3))
n=3000;ax[0].plot(rhs[:n],lhs[:n],'.',ms=2,color='c',label='random triples');
ix=np.where(v[:n])[0];ax[0].plot(rhs[:n][ix],lhs[:n][ix],'r.',ms=3,label='violating');mx=min(6,rhs[:n].max());ax[0].plot([0,mx],[0,mx],'k--',label='equality');ax[0].set_xlim(0,mx);ax[0].set_ylim(0,mx)
ax[0].set_xlabel('$D(P\\|Q)+D(Q\\|R)$ (bit)');ax[0].set_ylabel('$D(P\\|R)$ (bit)');ax[0].legend(fontsize=7.5,loc='upper left')
for f,l,c,ls in ((lambda p,q:D(p,q),'$D(P\\|R)$ vs sum, KL','r','-'),):pass
s1=np.sqrt(np.maximum(js(P,R),0));s2=sj(P,Q)+sj(Q,R);ax[1].plot(s2[:n],s1[:n],'.',ms=2,color='b',label='random triples');ax[1].plot([0,1],[0,1],'k--',label='equality')
ax[1].set_xlim(0,1.6);ax[1].set_ylim(0,1.05);ax[1].set_xlabel('$\\sqrt{\\mathrm{JS}(P,Q)}+\\sqrt{\\mathrm{JS}(Q,R)}$');ax[1].set_ylabel('$\\sqrt{\\mathrm{JS}(P,R)}$');ax[1].legend(fontsize=7.5,loc='upper left')
fig.tight_layout();fs.save(fig,'ch02_more4_notmetric',params=dict(seed=4,triples=M))
