import numpy as np, itertools
from scipy.optimize import minimize_scalar
H=lambda p:-sum(x*np.log2(x) for x in np.atleast_1d(p) if x>0)
h=lambda p:H([p,1-p])
conv=lambda a,b:a*(1-b)+(1-a)*b
# P567
a1,a2=0.1,0.1
print('P567 C1',1-h(a1),'C2',1-h(conv(a1,a2)))
for b in [0,0.05,0.1,0.2,0.3,0.5]: print(b,h(conv(b,a1))-h(a1),1-h(conv(conv(b,a1),a2)))
# P563
for al in [0.2,0.25]:
    be=1/6-al/2; Hxy=-3*al*np.log2(al)-6*be*np.log2(be); print('P563',al,be,Hxy,Hxy-np.log2(3),3*al)
# P564 / binary adder
def mac(P,Q):
    p1=np.array(P);p2=np.array(Q)
    py={}
    for i,x in enumerate(p1):
        for j,y in enumerate(p2): py[i+j]=py.get(i+j,0)+x*y
    return H(list(py.values()))
print('P564 sum',mac([.5,.5],[.5,.5]), 'R1 corner',1,'R2',mac([.5,.5],[.5,.5])-1)
# P565
def p565(al,be,ga,m):
    L=np.log2(m-1)
    Hj=H([al,be,ga])+(be+ga)*L
    H1=H([al+be,ga])+ga*L; H2=H([al+ga,be])+be*L
    return Hj,Hj-H2,Hj-H1
print('P565',p565(.5,.3,.2,5))
# brute check
al,be,ga,m=.5,.3,.2,5
P=np.zeros((m,m));P[0,0]=al;P[0,1:]=be/(m-1);P[1:,0]=ga/(m-1)
Hj=H(P.ravel());print(Hj,Hj-H(P.sum(0)),Hj-H(P.sum(1)))
# P568
for p1,p2 in [(.5,.5),(.2,.3)]:
    s=p1*p2+(1-p1)*(1-p2);t=1-s
    print('P568',p1,p2,s*h(p1*p2/s),t*h(p1*(1-p2)/t),h(p1)+h(p2))
# P569
ps=np.linspace(1e-6,1-1e-6,200001);R1=h(ps) if False else np.array([h(p) for p in ps[::100]]);
f=lambda p:-(h(p)+p*np.log2(3));r=minimize_scalar(f,bounds=(0,1),method='bounded');print('P569',r.x,-r.fun,h(.75),.75*np.log2(3),h(.5),.5*np.log2(3))
# P570
def sw3(p):
    from math import comb
    X=[];
    pr={}
    for z in itertools.product([0,1],repeat=3):
        pz=np.prod([p if b else 1-p for b in z]);x=(z[0],z[0]+z[1],sum(z));pr[x]=pr.get(x,0)+pz
    keys=list(pr);P=np.array([pr[k] for k in keys])
    def Hs(idx):
        d={}
        for k,v in zip(keys,P): d[tuple(k[i] for i in idx)]=d.get(tuple(k[i] for i in idx),0)+v
        return H(list(d.values()))
    HH=Hs([0,1,2]);out={}
    for S in [(0,),(1,),(2,),(0,1),(0,2),(1,2)]:
        Sc=[i for i in range(3) if i not in S];out[S]=HH-Hs(Sc)
    return HH,out
print('P570',sw3(.5),2*.25*2/2, 3*h(.5)-H([1/8,3/8,3/8,1/8]),sw3(.2),2*.2*.8,h(.2))
# P576
a1,a2,N1,N2,Pw=1,.5,1,1,10
C=lambda x:.5*np.log2(1+x)
print('P576 a',C(Pw*(a1**2/N1+a2**2/N2)));n1,n2=N1/a1**2,N2/a2**2
for b in [0,.2,.5,.8,1]:print(b,C(b*Pw/n1),C((1-b)*Pw/(b*Pw+n2)))
# P577
m,P,N=4,1,1;Pn=m*P*(m*P+N)/N;print('P577',Pn,C(Pn/(m*P+N)),C(m*P/N),C(P/N)+0)
# P573 identity
P1,P2,N=3.,5.,2.;print(C(P1/N)+C(P2/(P1+N)),C((P1+P2)/N))
# P575
M=10;print('P575',np.log2(M+2),np.log2(M)/(M+2),np.log2((2*M+1)/(M+2)))
# P580
q=.3;V=H([(1-q)**2,2*q*(1-q),q*q]);print('P580',V,V-h(q*q),2*q*(1-q),2*h(q)-V)
# P582
print('P582',np.log2(6),np.log2(6)-np.log2(3),np.log2(3))
# P562 grid check R1 value ok; P572
for W in [1,10,100,1e4]:print('P572',W,W*np.log2(1+1/W),1/np.log(2))
# P574 numeric
Pa,Pb,Nn,W=10,4,1,1
g=lambda w:-(.5*w*np.log2(1+Pa/(Nn*w))+.5*(W-w)*np.log2(1+Pb/(Nn*(W-w))))
r=minimize_scalar(g,bounds=(1e-6,1-1e-6),method='bounded');print('P574',r.x,Pa/(Pa+Pb))
