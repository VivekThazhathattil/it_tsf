import numpy as np, time, sys, copy, timeit
print(sys.version.split()[0], np.__version__)
# python fundamentals
def f(x, l=[]): l.append(x); return l
print(f(1), f(2), f(3,[]))
a=[[0]*3]*3; a[0][0]=1; print(a)
b=[[0]*3 for _ in range(3)]; b[0][0]=1; print(b)
fs=[lambda: i for i in range(3)]; print([g() for g in fs]); fs=[lambda i=i: i for i in range(3)]; print([g() for g in fs])
x=256;y=256;print(x is y, 1000==1000.0, 0.1+0.2==0.3, np.isclose(0.1+0.2,0.3))
n=257; m=257; print((lambda: (n is m))())
L=[1,[2,3]]; S=L.copy(); D=copy.deepcopy(L); L[1].append(4); print(S,D)
print(sys.getsizeof([0]*1000), np.zeros(1000).nbytes, sys.getsizeof(list(range(1000))), sys.getsizeof(0))
import numpy as np
N=10**6
t=timeit.repeat(lambda: sum([i*i for i in range(N)]),number=1,repeat=3); print('py loop sum sq',min(t))
v=np.arange(N,dtype=np.int64)
t2=timeit.repeat(lambda: np.dot(v,v),number=10,repeat=5); print('np dot',min(t2)/10)
print('ratio',min(t)/(min(t2)/10))
g=(i*i for i in range(N)); print(sys.getsizeof(g))
# numpy
A=np.random.default_rng(0).standard_normal((2000,2000))
t=timeit.repeat(lambda: A+1,number=5,repeat=3); print('add',min(t)/5)
def loop_add(A):
    B=np.empty_like(A)
    for i in range(A.shape[0]):
        for j in range(A.shape[1]): B[i,j]=A[i,j]+1
    return B
S=A[:200,:200]; t=timeit.repeat(lambda: loop_add(S),number=1,repeat=3); print('loop 200x200',min(t), 'extrapolated 2000^2', min(t)*100)
for dt in (np.float64,np.float32,np.float16,np.int8): print(dt.__name__, np.zeros((1000,1000),dt).nbytes/1e6,'MB')
B=A[::2]; print(np.shares_memory(A,B), np.shares_memory(A,A[[0,2]]), A.T.flags['C_CONTIGUOUS'])
t=timeit.repeat(lambda: A.sum(axis=0),number=10,repeat=3); t1=timeit.repeat(lambda: A.sum(axis=1),number=10,repeat=3); print('sum ax0',min(t)/10,'ax1',min(t1)/10)
At=np.ascontiguousarray(A.T)
t=timeit.repeat(lambda: A.T.copy(),number=3,repeat=3); print('transpose copy',min(t)/3)
# broadcasting
a=np.arange(3); b=np.arange(3)[:,None]; print((a+b).shape, (np.arange(3)+np.arange(4)[:,None]).shape)
try: np.ones(3)+np.ones(4)
except Exception as e: print(e)
X=np.random.default_rng(1).standard_normal((5000,3))
t=timeit.repeat(lambda: np.sqrt(((X[:,None,:]-X[None,:,:])**2).sum(-1)),number=1,repeat=3); print('bcast dist',min(t), 'tmp bytes', 5000*5000*3*8/1e6)
def d2(X): s=(X**2).sum(1); return np.sqrt(np.maximum(s[:,None]+s[None,:]-2*X@X.T,0))
t=timeit.repeat(lambda: d2(X),number=1,repeat=3); print('gram dist',min(t)); 
D1=np.sqrt(((X[:1000,None,:]-X[None,:1000,:])**2).sum(-1)); D2=d2(X[:1000]); print('maxdiff',abs(D1-D2).max())
# identity cancellation
Y=1e8+np.random.default_rng(2).standard_normal((50,3)); 
Dd=np.sqrt(((Y[:,None]-Y[None])**2).sum(-1)); s=(Y**2).sum(1); Dg=np.sqrt(np.maximum(s[:,None]+s[None]-2*Y@Y.T,0)); print('offset 1e8 err',abs(Dd-Dg).max(), Dd.mean())
# solve vs inv
from scipy.linalg import hilbert
for n in (8,12):
    H=hilbert(n); xt=np.ones(n); b=H@xt
    xs=np.linalg.solve(H,b); xi=np.linalg.inv(H)@b
    print(n,'cond',np.linalg.cond(H),'err solve',np.linalg.norm(xs-xt),'inv',np.linalg.norm(xi-xt))
M=np.random.default_rng(3).standard_normal((2000,2000)); bb=np.random.default_rng(4).standard_normal(2000)
t=timeit.repeat(lambda: np.linalg.solve(M,bb),number=1,repeat=3); t2=timeit.repeat(lambda: np.linalg.inv(M)@bb,number=1,repeat=3); print('solve',min(t),'inv',min(t2))
# einsum
P=np.random.default_rng(5).standard_normal((64,128,32)); Q=np.random.default_rng(6).standard_normal((64,32,16))
print(np.allclose(np.einsum('bij,bjk->bik',P,Q),P@Q))
