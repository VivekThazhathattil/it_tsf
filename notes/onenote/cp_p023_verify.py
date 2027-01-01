import numpy as np, itertools, math
h=lambda p: 0 if p in(0,1) else -p*np.log2(p)-(1-p)*np.log2(1-p)
# P544 LZ78 parse
def lz(s):
    ph=[];seen=set();cur=''
    for ch in s:
        cur+=ch
        if cur not in seen: seen.add(cur);ph.append(cur);cur=''
    return ph,cur
s='0'+'00'+'001'+'00000011010111'
print(lz(s))
print(lz('00000011010111'))
# slowest: 0^n, fastest: all strings by length
for n in [100,1000,10000]:
    print(n,len(lz('0'*n)[0]),math.sqrt(2*n))
def fast(n):
    out='';L=1
    while len(out)<n:
        out+=''.join(''.join(t) for t in itertools.product('01',repeat=L));L+=1
    return out[:n]
for n in [100,1000,10000,100000]:
    c=len(lz(fast(n))[0]);print('fast',n,c,n/math.log2(n))
print('LZ77',[ (1+math.ceil(math.log2(4096))+math.ceil(math.log2(256)), k*9) for k in (1,2,3)])
# P552
best=0
def info(p,q):
    py=p+q-1.5*p*q
    return h(py)-p*q, h(py)-(p*q)*1  # I(X1X2;Y)
def I1(p,q): # I(X1;Y|X2)=sum_x2 P(x2)[H(Y|x2)-H(Y|X1,x2)]
    # x2=0: Y=X1 -> h(p), cond 0; x2=1: Y=1 if x1=0, Bern(1/2) if x1=1: H(Y|x2=1)=h(p/2)... P(Y=1)=1-p+p/2=1-p/2 ; H(Y|X1,x2=1)=p
    return (1-q)*h(p)+q*(h(1-p/2)-p)
g=np.linspace(0,1,401);m=0;arg=None;ms=0
for p in g:
    for q in g:
        I=info(p,q)[0];a=I1(p,q);b=I1(q,p);v=min(a,b,I/2)
        if v>m:m=v;arg=(p,q)
        ms=max(ms,I)
print('best sym rate no time sharing',m,arg,'max sum',ms)
print(info(.5,.5),I1(.5,.5))
# P547 coop
print(np.log2(3))
# P555
p,r=0.3,0.1;pr=p*(1-r)+(1-p)*r
print(h(p),h(r),h(pr),h(p)+h(r)-h(pr),h(p)+h(r))
# P558
al=0.1;be=0.1;ab=al*(1-be)+(1-al)*be;print(ab,1-h(al),1-h(ab))
# P546 Tunstall
def tun(p,D):
    leaves=[(1.0,0)]; 
    leaves=[(q,1) for q in p]; 
    import heapq
    hp=[(-q,q,1) for q in p]; heapq.heapify(hp)
    while len(hp)+len(p)-1<=D:
        _,q,d=heapq.heappop(hp)
        for pi in p: heapq.heappush(hp,(-q*pi,q*pi,d+1))
    EL=0
    # EL=sum of internal node probs: compute from leaves: EL=sum_leaves P*depth
    return sum(q*d for _,q,d in hp),len(hp)
p=[0.9,0.1];H=h(0.1)
for D in [3,5,10,50,200,1000,5000]:
    EL,Dd=tun(p,D);R=np.log2(Dd)/EL;pm=0.1
    print(Dd,EL,R,H,H/(1-np.log2(1/pm)/np.log2(Dd)) if np.log2(Dd)>np.log2(1/pm) else None)
# P550 numbers
f=lambda x:.5*np.log2(1+x);print(f(10),f(4),f(14))
