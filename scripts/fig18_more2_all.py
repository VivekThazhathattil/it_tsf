"""Round-2 figures for chapter 18: Han-Kobayashi as two MACs + LP, alignment leakage, IC vs MAC regions, Gaussian DF, max-flow / Steiner packing."""
import numpy as np, itertools, figstyle as fs
from figstyle import plt
from scipy.optimize import linprog
C=lambda x:0.5*np.log2(1+x)
# A: symmetric HK sum rate via LP. users: c1,p1,c2,p2 (rates variables x0..x3)
def hk_lp(S,I,lam):
    Pc=(1-lam); pw={'c1':Pc*S,'p1':lam*S,'c2':Pc*I,'p2':lam*I}
    A=[];b=[]
    def rx(own,oth,ownp,othp,noise):
        names=[own[0],own[1],oth[0]]  # own common, own private, other common
        idx={own[0]:own[0],own[1]:own[1]}
        for r in range(1,4):
            for T in itertools.combinations(names,r):
                if T==(oth[0],): continue
                row=np.zeros(4); 
                for t in T: row[IDX[t]]=1
                A.append(row); b.append(C(sum(PW[t] for t in T)/noise))
    for (own,oth,pr_oth) in [(('c1','p1'),('c2','p2'),'p2'),(('c2','p2'),('c1','p1'),'p1')]:
        IDX={'c1':0,'p1':1,'c2':2,'p2':3}; PW=dict(c1=Pc*S,p1=lam*S,c2=Pc*S,p2=lam*S)
        # powers at the receiver: own signals scaled by S, other's by I
        PW2={}
        if own[0]=='c1': PW2={'c1':Pc*S,'p1':lam*S,'c2':Pc*I}; noise=1+lam*I
        else: PW2={'c2':Pc*S,'p2':lam*S,'c1':Pc*I}; noise=1+lam*I
        PW=PW2; names=[own[0],own[1],oth[0]]
        for r in range(1,4):
            for T in itertools.combinations(names,r):
                if T==(oth[0],): continue
                row=np.zeros(4)
                for t in T: row[IDX[t]]=1
                A.append(row); b.append(C(sum(PW[t] for t in T)/noise))
    res=linprog(-np.ones(4),A_ub=np.array(A),b_ub=b,bounds=[(0,None)]*4)
    return -res.fun
def hk_sum(S,I,full=False):
    lams=list(np.linspace(0,1,41))+[min(1.,1./I)]
    v=[(hk_lp(S,I,l),l) for l in lams]
    return max(v) if full else max(v)[0]
S=100.; al=np.linspace(0.02,2.0,60); I=S**al
hk=[hk_sum(S,i) for i in I]; tin=[2*C(S/(1+i)) for i in I]; dec=[min(2*C(S),C(S+i)) for i in I]
tdma=[C(S)]*len(I)
fig,ax=plt.subplots(figsize=(5.0,3.5))
n=2*C(S)
ax.plot(al,np.array(hk)/n,'k-',label='Han-Kobayashi (best power split)'); ax.plot(al,np.array(tin)/n,'r--',label='treat as noise'); ax.plot(al,np.array(dec)/n,'b-.',label='decode both messages'); ax.plot(al,np.array(tdma)/n,'g:',label='time sharing')
ax.set_xlabel(r'$\alpha=\log \mathrm{INR}/\log \mathrm{SNR}$'); ax.set_ylabel('sum rate / $2\\,\\mathcal{C}(S)$'); ax.legend(fontsize=7,loc='lower left'); ax.set_ylim(0,1.05)
fs.save(fig,'ch18_more2_hk',params=dict(S=S))
for a in (0.5,1.0,1.5):
    i=S**a; print(a,hk_sum(S,i,True),hk_lp(S,i,min(1,1/i)),2*C(S/(1+i)),min(2*C(S),C(S+i)),C(S),2*C(S))
# B: min-leakage alignment
def ia(K,M,d,iters=300,seed=0):
    r=np.random.default_rng(seed); H=[[ (r.standard_normal((M,M))+1j*r.standard_normal((M,M)))/np.sqrt(2) for j in range(K)] for k in range(K)]
    V=[np.linalg.qr(r.standard_normal((M,d))+1j*r.standard_normal((M,d)))[0] for _ in range(K)]; out=[]
    def mineig(Q):
        w,v=np.linalg.eigh(Q); return v[:,:d],w[:d].sum()
    for it in range(iters):
        U=[];L=0
        for k in range(K):
            Q=sum(H[k][j]@V[j]@V[j].conj().T@H[k][j].conj().T for j in range(K) if j!=k); u,l=mineig(Q); U.append(u); L+=l
        out.append(L)
        Vn=[]
        for j in range(K):
            Q=sum(H[k][j].conj().T@U[k]@U[k].conj().T@H[k][j] for k in range(K) if k!=j); v,_=mineig(Q); Vn.append(v)
        V=Vn
    return np.array(out)
fig,ax=plt.subplots(figsize=(4.8,3.4))
for (K,M,d),c,ls in [((3,2,1),'k','-'),((3,4,2),'r','--'),((4,2,1),'b','-.'),((3,3,2),'g',':')]:
    L=ia(K,M,d); ax.semilogy(np.arange(len(L)),np.maximum(L,1e-16),color=c,ls=ls,label='$K=%d,\\ M=%d,\\ d=%d$'%(K,M,d)); print(K,M,d,L[0],L[10],L[-1],'proper',2*M>=(K+1)*d)
ax.set_xlabel('iteration'); ax.set_ylabel('total leaked interference power'); ax.legend(fontsize=7); ax.set_xlim(0,150)
fs.save(fig,'ch18_more2_ia',params=dict(seed=0))
# C: IC vs MAC pentagons (strong interference S=10, I=20)
S,I=10.,20.
fig,ax=plt.subplots(figsize=(4.6,4.0))
def pent(a,b,s): return [(0,0),(a,0),(a,s-a),(s-b,b),(0,b),(0,0)]
p1=pent(C(S),C(I),C(S+I)) # rx1: R1<=C(S),R2<=C(I)
p2=pent(C(I),C(S),C(S+I)) # rx2: R1<=C(I), R2<=C(S)
ax.plot(*zip(*p1),'r--',label='receiver 1 as MAC'); ax.plot(*zip(*p2),'b-.',label='receiver 2 as MAC')
inter=[(0,0),(C(S),0),(C(S),C(S+I)-C(S)),(C(S+I)-C(S),C(S)),(0,C(S)),(0,0)]
ax.fill(*zip(*inter),color='0.85'); ax.plot(*zip(*inter),'k-',label='interference channel')
tin=C(S/(1+I)); ax.plot(tin,tin,'ms',label='treat as noise'); 
ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)'); ax.legend(fontsize=7,loc='upper right'); ax.set_xlim(0,2.4); ax.set_ylim(0,2.4)
fs.save(fig,'ch18_more2_icmac',params=dict(S=S,I=I))
print('IC',C(S),C(I),C(S+I),2*C(S),tin*2,C(S)); print(inter)
# D: Gaussian DF
SSD,SSR,SRD=1.,100.,10.; rho=np.linspace(0,1,300)
t1=C((1-rho**2)*SSR); t2=C(SSD+SRD+2*rho*np.sqrt(SSD*SRD))
r=np.sqrt(((-2*np.sqrt(SSD*SRD))+0)**2) 
a=SSR; b=2*np.sqrt(SSD*SRD); c=SSD+SRD-SSR-1+0  # 1+SSR(1-rho^2)=1+SSD+SRD+b rho -> SSR rho^2 + b rho + (SSD+SRD-SSR)=0
rs=(-b+np.sqrt(b*b-4*a*(SSD+SRD-SSR)))/(2*a); Rdf=C(SSD+SRD+b*rs); print('rho*',rs,'R_DF',Rdf,'rho0',min(C(SSR),C(SSD+SRD)),'direct',C(SSD))
fig,ax=plt.subplots(figsize=(4.8,3.4)); ax.plot(rho,t1,'r--',label='relay decodes: $\\mathcal{C}((1-\\rho^2)S_{SR})$'); ax.plot(rho,t2,'b-.',label='destination decodes: coherent combining')
ax.plot(rho,np.minimum(t1,t2),'k-',lw=2,label='$\\min$ (DF rate)'); ax.plot(rs,Rdf,'ko'); ax.set_xlabel('correlation $\\rho$ between source and relay signals'); ax.set_ylabel('rate (bit per use)'); ax.legend(fontsize=7,loc='lower left')
fs.save(fig,'ch18_more2_df',params=dict(SSD=SSD,SSR=SSR,SRD=SRD))
# E: max-flow (Edmonds-Karp) and Steiner packing LP on butterfly
nodes=['S','A','B','C','D','T1','T2']; E=[('S','A'),('S','B'),('A','T1'),('B','T2'),('A','C'),('B','C'),('C','D'),('D','T1'),('D','T2')]
def maxflow(s,t):
    cap={e:1 for e in E}; flow={e:0 for e in E}; tot=0
    while True:
        par={s:None}; q=[s]
        while q and t not in par:
            u=q.pop(0)
            for (x,y) in E:
                if x==u and y not in par and cap[(x,y)]-flow[(x,y)]>0: par[y]=((x,y),1); q.append(y)
                if y==u and x not in par and flow[(x,y)]>0: par[x]=((x,y),-1); q.append(x)
        if t not in par: return tot
        v=t
        while par[v]: e,sg=par[v]; flow[e]+=sg; v=e[0] if sg==1 else e[1]
        tot+=1
print('maxflow',maxflow('S','T1'),maxflow('S','T2'))
trees=[]
for r in range(1,len(E)+1):
    for sub in itertools.combinations(E,r):
        # arborescence from S: each non-root node at most one incoming edge, all reachable from S, contains T1,T2, minimal (every leaf is a sink)
        inc={};ok=True
        for x,y in sub:
            if y in inc: ok=False;break
            inc[y]=x
        if not ok: continue
        reach={'S'};ch=True
        while ch:
            ch=False
            for x,y in sub:
                if x in reach and y not in reach: reach.add(y);ch=True
        if not(len(reach)==len(sub)+1 and 'T1' in reach and 'T2' in reach): continue
        outs={x for x,y in sub}
        if any(y not in outs and y not in('T1','T2') for x,y in sub): continue
        trees.append(sub)
A=np.array([[1 if e in t else 0 for t in trees] for e in E]); res=linprog(-np.ones(len(trees)),A_ub=A,b_ub=np.ones(len(E)),bounds=[(0,None)]*len(trees))
print('Steiner trees',len(trees),'LP routing rate',-res.fun)
