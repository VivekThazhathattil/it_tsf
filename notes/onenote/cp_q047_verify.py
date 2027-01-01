import numpy as np, heapq, itertools
def huff(p):
    h=[(x,i,[i]) for i,x in enumerate(p)];heapq.heapify(h);L=[0]*len(p);c=len(p)
    while len(h)>1:
        a=heapq.heappop(h);b=heapq.heappop(h)
        for i in a[2]+b[2]:L[i]+=1
        heapq.heappush(h,(a[0]+b[0],c,a[2]+b[2]));c+=1
    return L
H=lambda p:-sum(x*np.log2(x) for x in p if x>0)
# Q914: code {0,01,11}: parses of 0 1^k
C=['0','01','11']
def parses(s):
    if s=='':return 1
    return sum(parses(s[len(c):]) for c in C if s.startswith(c))
print([ (k,parses('0'+'1'*k)) for k in range(0,8)])
# Q925
p=[.5,.25,.125,.125];l=huff(p);print(l,sum(2.**-x for x in l),np.dot(p,l),H(p))
p=[.4,.2,.2,.1,.1];l=huff(p);print(l,sum(2.**-x for x in l),np.dot(p,l),H(p))
# Q928
print(sum(2.**-x for x in [1,1,2,3]),sum(2.**-x for x in [1,2,2,3]),sum(2.**-x for x in [1,2,3,3]))
p=[.4,.3,.2,.1];l=huff(p);print(l,np.dot(p,l),H(p),np.dot(p,[1,1,2,3]))
# Q929
print(sum(3.**-x for x in [1,2,2]),sum(3.**-x for x in [1,1,2,2,2]))
p=[.5,.25,.25];print(H(p)/np.log2(3),np.dot(p,[1,1,1]))
# Q931
p=[.35,.17,.17,.16,.15];lh=huff(p);print(lh,np.dot(p,lh),H(p))
ls=[2,2,2,3,3];print(np.dot(p,ls),sum(2.**-x for x in ls))
print([np.ceil(-np.log2(x)) for x in p],np.dot(p,[np.ceil(-np.log2(x)) for x in p]))
