import numpy as np
from math import comb,log2
p=np.array([[.4,.1],[.1,.4]]);H=lambda v:-sum(x*np.log2(x) for x in np.ravel(v) if x>0)
print('H(X,Y)',H(p),'H(X)',H(p.sum(0)),'I',2*H(p.sum(0))-H(p),'H(Y|X)',H(p)-1)
n=100;e=.1;print('size 2^nH',n*H(p))
b=np.array([.9,.1]);Z=-np.log2(b);print('H',H(b),'Z',Z,'var',(b*(Z-H(b))**2).sum())
r=.8;print('I gauss',-.5*np.log2(1-r*r))
q=np.array([.5,.25,.25]);print('H',H(q),'mixed emp',.5*1+.5*2)
for n in (100,1000):print(n,'types',comb(n+2,2),'overhead bits/sym',log2(comb(n+2,2))/n) # 3-letter
n=1000;print('binary types',n+1,log2(n+1)/n)
rng=np.random.default_rng(0);N=200000;n=200
x=rng.random((N,n))<.1;k=x.sum(1);s=(n-k)*Z[0]+k*Z[1];print('mc mean',s.mean()/n,'std*sqrt n',s.std()/np.sqrt(n))
print('weak fails: not strong yes')
