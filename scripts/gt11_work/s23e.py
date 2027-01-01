import numpy as np, math
# two blocks of 50 nodes, complete inside, one directed link out of each block with prob 1 => lambda2 of P near 1
n=100;A=np.zeros((n,n));A[:50,:50]=1;A[50:,50:]=1;np.fill_diagonal(A,0);A[0,50]=1;A[50,0]=1
P=A/A.sum(1)[:,None];print(sorted(abs(np.linalg.eigvals(P)))[-3:])
al=0.85;ref=np.linalg.solve(np.eye(n)-al*P.T,(1-al)/n*np.ones(n))
x=np.zeros(n);x[0]=1
for it in range(1,1000):
    x=al*P.T@x+(1-al)/n
    if np.abs(x-ref).sum()<1e-8:break
print(it, math.log(1e-8/ (np.abs(np.zeros(n)+0 -ref).sum()+0))/math.log(al))
