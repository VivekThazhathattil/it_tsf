import numpy as np, itertools
rng=np.random.default_rng(1)
h=lambda p:-sum(x*np.log2(x) for x in np.atleast_1d(p) if x>0)
hb=lambda p:h([p,1-p])
# Q650 noisy 4-action empowerment
p=.9;print('Q650 C=',2-h([p,.1/3,.1/3,.1/3]))
# Q653/656/657 chain X->Z->Y, BSC(.1) twice
def mi_from(P):  # P[x,y,z]
    P=P/P.sum();pz=P.sum((0,1));pxz=P.sum(1);pyz=P.sum(0);px=P.sum((1,2));py=P.sum((0,2));pxy=P.sum(2)
    Ixy=sum(P[x,y,z]*0+pxy[x,y]*np.log2(pxy[x,y]/px[x]/py[y]) for x in range(P.shape[0]) for y in range(P.shape[1]) if pxy[x,y]>0)
    Ixyz=sum(P[x,y,z]*np.log2(P[x,y,z]*pz[z]/pxz[x,z]/pyz[y,z]) for x,y,z in np.ndindex(*P.shape) if P[x,y,z]>0)
    return Ixy,Ixyz
P=np.zeros((2,2,2))
for x,z,y in itertools.product(range(2),repeat=3):
    P[x,y,z]=.5*(.9 if z==x else .1)*(.9 if y==z else .1)
print('chain',mi_from(P),'expect',1-hb(.18))
# collider XOR
P=np.zeros((2,2,2))
for x,y in itertools.product(range(2),repeat=2):P[x,y,x^y]=.25
print('xor',mi_from(P))
# Q655 identity check on random 3-var pmf
P=rng.random((3,2,4));P/=P.sum()
H=lambda A:-(A[A>0]*np.log2(A[A>0])).sum()
Hxyz=H(P);Hxy=H(P.sum(2));Hxz=H(P.sum(1));Hyz=H(P.sum(0));Hx=H(P.sum((1,2)));Hy=H(P.sum((0,2)));Hz=H(P.sum((0,1)))
Ixy=Hx+Hy-Hxy;Ixy_z=Hxz+Hyz-Hz-Hxyz;Ixz=Hx+Hz-Hxz;Ixz_y=Hxy+Hyz-Hy-Hxyz
print('Q655',Ixy,Ixy_z+Ixz-Ixz_y, 'II',Hx+Hy+Hz-Hxy-Hxz-Hyz+Hxyz, Ixy-Ixy_z)
# Q660
r=np.array([[1,.8,.6],[.8,1,.5],[.6,.5,1]]) # X,Y,Z
pc=(.8-.6*.5)/np.sqrt((1-.36)*(1-.25));print('pc',pc,-.5*np.log2(1-pc**2))
S=r;Sx_z=S[0,0]-S[0,2]**2/S[2,2];Sx_yz=S[0,0]-S[0,1:]@np.linalg.inv(S[1:,1:])@S[1:,0]
print('schur',.5*np.log2(Sx_z/Sx_yz))
# Q662
print('Q662',1-hb(.28),1-hb(.2),(1-hb(.28))/(1-hb(.2)),(1-.2)**2)
Hb=hb
# check eta BSC(.1)=0.64 via ratio of KL with X weak
d=.1
def Iratio(a):  # X uniform, Y = X through BSC(a), W through BSC(d)
    return (1-hb(a*(1-d)+(1-a)*d))/(1-hb(a))
print([Iratio(a) for a in (.2,.4,.49,.499)],(1-2*d)**2)
# Q663 randomized response
for eps in (1,2):
    dl=1/(1+np.exp(eps));print('Q663',eps,dl,1-hb(dl))
# Q658 plug-in bias
def plug(N,K=4,rep=300):
    out=[]
    for _ in range(rep):
        x=rng.integers(K,size=N);y=rng.integers(K,size=N);z=rng.integers(4,size=N)
        c=np.zeros((K,K,4));np.add.at(c,(x,y,z),1);c/=N
        pz=c.sum((0,1));pxz=c.sum(1);pyz=c.sum(0)
        s=0
        for a,b,e in np.ndindex(*c.shape):
            if c[a,b,e]>0:s+=c[a,b,e]*np.log2(c[a,b,e]*pz[e]/pxz[a,e]/pyz[b,e])
        out.append(s)
    return np.mean(out)
print('Q658',plug(400),9*4/(2*400*np.log(2)),plug(4000),9*4/(2*4000*np.log(2)))
# Q673
P=np.array([[.9,.1],[.3,.7]]);pi=np.array([.75,.25]);print('Q673',sum(pi[i]*hb(P[i,0]) for i in range(2)))
# H(X^n)/n
def Hn(n):
    tot=0;pp=[]
    for s in itertools.product(range(2),repeat=n):
        p=pi[s[0]]
        for a,b in zip(s,s[1:]):p*=P[a,b]
        pp.append(p)
    return h(pp)
print([Hn(n)/n for n in (1,2,4,8,12)],[Hn(n)-Hn(n-1) for n in (2,3,6)],h(pi))
# Q674 xor
