import numpy as np
rng=np.random.default_rng(1)
print("== E skip gradient: L layers width n, h=tanh(W h) vs h + tanh(W h)*alpha")
def gradnorms(L,n,skip,scale=1.0):
    Ws=[rng.normal(size=(n,n))*scale/np.sqrt(n) for _ in range(L)]
    h=rng.normal(size=n);Js=[]
    for W in Ws:
        z=W@h;a=np.tanh(z);J=(1-a**2)[:,None]*W
        if skip: J=np.eye(n)+J;h=h+a
        else: h=a
        Js.append(J)
    g=rng.normal(size=n);g/=np.linalg.norm(g);norms=[]
    for J in reversed(Js): g=J.T@g;norms.append(np.linalg.norm(g))
    return norms[::-1]
for skip in (0,1):
    r=np.mean([gradnorms(50,64,skip) for _ in range(20)],axis=0)
    print('skip',skip,'||dL/dh_l|| at l=1,10,25,50 (backward-propagated from layer 50):',r[0],r[9],r[24],r[49])
print("== F BPTT gradient check")
n,d,T=4,2,6
W=rng.normal(size=(n,n))*0.5;U=rng.normal(size=(n,d));v=rng.normal(size=n);xs=rng.normal(size=(T,d))
def fwd(W,U):
    h=np.zeros(n);hs=[h]
    for t in range(T): h=np.tanh(W@h+U@xs[t]);hs.append(h)
    return hs
def loss(W,U): return 0.5*(v@fwd(W,U)[-1])**2
hs=fwd(W,U);yhat=v@hs[-1];dh=yhat*v;gW=np.zeros_like(W);gU=np.zeros_like(U)
for t in range(T,0,-1):
    dz=dh*(1-hs[t]**2);gW+=np.outer(dz,hs[t-1]);gU+=np.outer(dz,xs[t-1]);dh=W.T@dz
eps=1e-6;nW=np.zeros_like(W)
for i in range(n):
    for j in range(n):
        E=np.zeros_like(W);E[i,j]=eps;nW[i,j]=(loss(W+E,U)-loss(W-E,U))/(2*eps)
print('BPTT vs FD max err',abs(gW-nW).max())
# spectral radius & gradient growth
for rho in (0.5,0.9,1.0,1.5,3.0):
    Wr=rng.normal(size=(n:=32,n));Wr*=rho/max(abs(np.linalg.eigvals(Wr)))
    h=np.zeros(n);P=np.eye(n);nn=[]
    for t in range(60):
        h=np.tanh(Wr@h+rng.normal(size=n)*0.3);P=((1-h**2)[:,None]*Wr)@P if t else ((1-h**2)[:,None]*Wr)
        if t+1 in (10,30,60): nn.append(np.linalg.norm(P,2))
    print('rho(W)=',rho,'||dh_t/dh_0||_2 at t=10,30,60:',['%.2e'%x for x in nn])
print("clip: g=(30,40) norm 50 threshold 5 ->",np.array([30,40])*5/50)
print("== G LSTM/GRU params")
for nh,nd in ((128,64),(512,512)): print(nh,nd,'RNN',nh*(nh+nd)+nh,'GRU',3*(nh*(nh+nd)+nh),'LSTM',4*(nh*(nh+nd)+nh))
# LSTM cell memory: dc_T/dc_0 = prod f_t
for b in (0,1,2):
    f=1/(1+np.exp(-(b+0.5*rng.normal(size=1000))));print('forget bias',b,'mean f',f.mean(),'f^100',f.mean()**100)
print("== I beam vs greedy")
# step1: A .5, B .4,C .1 ; after A: x .5,y .5 ... after B: x .9
p1={'A':.5,'B':.4,'C':.1};p2={'A':{'x':.4,'y':.3,'z':.3},'B':{'x':.9,'y':.05,'z':.05}}
print('greedy A,x',.5*.4,' best B,x',.4*.9)
print("== J attention = Nadaraya-Watson")
x=np.sort(rng.uniform(0,2*np.pi,40));y=np.sin(x)+0.1*rng.normal(size=40);q=np.linspace(0,2*np.pi,9)
for tau in (0.3,):
    a=np.exp(-(q[:,None]-x[None,:])**2/(2*tau**2));nw=(a/a.sum(1,keepdims=True))@y
    # dot-product attention with keys phi(x)=(x, -x^2/2), query (q/tau^2, 1/tau^2)... exp(q x/t2 - x^2/2t2) = gaussian up to q^2 factor
    Kf=np.stack([x,-x**2/2],1)/tau**2;Q=np.stack([q,np.ones_like(q)],1)
    s=Q@Kf.T;at=np.exp(s-s.max(1,keepdims=True));at/=at.sum(1,keepdims=True);print('NW==softmax(qK):',abs(at@y-nw).max())
print("== K permutation equivariance and RoPE")
d=8;X=rng.normal(size=(5,d));Wq,Wk,Wv=[rng.normal(size=(d,d)) for _ in range(3)]
def sa(X):
    S=(X@Wq)@(X@Wk).T/np.sqrt(d);A=np.exp(S-S.max(1,keepdims=True));A/=A.sum(1,keepdims=True);return A@(X@Wv)
P=rng.permutation(5);print('equivariance err',abs(sa(X[P])-sa(X)[P]).max())
def rope(x,pos,base=10000.):
    h=len(x)//2;th=pos*base**(-np.arange(h)/h);c,s=np.cos(th),np.sin(th);a,b=x[:h],x[h:];return np.concatenate([a*c-b*s,a*s+b*c])
q=rng.normal(size=8);k=rng.normal(size=8)
print('RoPE q.k at (m,n)=(3,1),(10,8),(100,98):',[rope(q,m)@rope(k,n) for m,n in ((3,1),(10,8),(100,98))])
print('KV cache bytes/token 32 layers d=4096 fp16:',2*32*4096*2, 'MiB/token',2*32*4096*2/2**20,' 4096 tokens GiB',2*32*4096*2*4096/2**30)
print('GQA 8 kv heads of 32:',2*32*4096*2/4/2**20,'MiB/token')
print("== Pre-LN vs Post-LN input sensitivity at init")
def ln(x): return (x-x.mean())/np.sqrt(x.var()+1e-5)
def stack(x,L,mode,Ws):
    for W in Ws[:L]:
        if mode=='post': x=ln(x+np.tanh(W@x))
        elif mode=='pre': x=x+np.tanh(W@ln(x))
    return x
n=64
for mode in ('post','pre'):
    res=[]
    for L in (6,24,96):
        Ws=[rng.normal(size=(n,n))/np.sqrt(n)*1.0 for _ in range(L)];x0=rng.normal(size=n)
        J=np.array([(stack(x0+1e-6*e,L,mode,Ws)-stack(x0-1e-6*e,L,mode,Ws))/2e-6 for e in np.eye(n)]).T
        res.append((L,np.linalg.norm(J,2),np.linalg.norm(stack(x0,L,mode,Ws))/np.linalg.norm(x0)))
    print(mode,res)
print("== L ViT")
img=rng.normal(size=(3,32,32));P=8;Wp=rng.normal(size=(16,3*P*P))
tok=np.stack([Wp@img[:,i:i+P,j:j+P].ravel() for i in range(0,32,P) for j in range(0,32,P)])
conv=np.zeros((16,4,4))
for o in range(16):
    for a in range(4):
        for b in range(4): conv[o,a,b]=(Wp[o].reshape(3,P,P)*img[:,a*P:(a+1)*P,b*P:(b+1)*P]).sum()
print('patch-embed = strided conv:',abs(tok-conv.reshape(16,16).T).max())
d,L,dff=768,12,3072;blk=4*d*d+4*d+2*d*dff+dff+d+4*d;emb=3*16*16*d+d+197*d+d
print('ViT-B/16 params',L*blk+emb+2*d+d*1000+1000,'tokens',(224//16)**2+1,'attn matrix entries/head',197**2)
print("== M GCN oversmoothing")
import networkx as nx
G=nx.karate_club_graph();A=nx.to_numpy_array(G);At=A+np.eye(34);D=At.sum(1);S=At/np.sqrt(np.outer(D,D))
ev=np.sort(np.linalg.eigvalsh(S));print('eig of renormalised adj: max',ev[-1],'second',ev[-2],'min',ev[0])
Ln=np.eye(34)-nx.normalized_laplacian_matrix(G).toarray();print('without self loops: min eig',np.linalg.eigvalsh(Ln)[0])
X=rng.normal(size=(34,1));X[:, 0]-=0
u=np.sqrt(D)/np.linalg.norm(np.sqrt(D));
H=X.copy()
for k in range(0,33):
    if k in (0,1,2,4,8,16,32):
        Hc=H-u[:,None]*(u@H);print(k,'||H - proj on sqrt(d)||/||H0||',np.linalg.norm(Hc)/np.linalg.norm(X),' Dirichlet-type energy ratio')
    H=S@H
print('predicted rate lambda2^k:',[ev[-2]**k for k in (1,2,4,8,16,32)])
