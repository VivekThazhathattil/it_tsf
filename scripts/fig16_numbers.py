import numpy as np
C=lambda x:0.5*np.log2(1+x)
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
P1,P2=10.,4.
print('GMAC corners',C(P1),C(P2),C(P1+P2),C(P1/(1+P2)),C(P2/(1+P1)))
print('SIC order 1 first: R2=C(P2)',C(P2),'R1=C(P1/(1+P2))',C(P1/(1+P2)))
print('sum',C(P1+P2),'tdma equal-time',0.5*C(2*P1)+0.5*C(2*P2)) # time sharing with power boost? same avg power
print('TDMA with avg power: ',0.5*C(2*P1)*1,0.5*C(2*P2))
lam=np.linspace(0,1,10001);f=lam*C(P1/lam)+(1-lam)*C(P2/(1-lam+1e-12))
print('FDMA sum max',f.max(),'lam',lam[f.argmax()],P1/(P1+P2)); 
print('FDMA lam=P1/(P1+P2): R1',lam[0]+0, (P1/(P1+P2))*C(P1/(P1/(P1+P2))), (P2/(P1+P2))*C(P2/(P2/(P1+P2))))
print('equal bw FDMA',0.5*C(2*P1),0.5*C(2*P2),0.5*C(2*P1)+0.5*C(2*P2))
# K users SNR 10 each
for K in [1,2,5,10,50]:
    print(K,C(K*10),K*(1/K)*C(K*10) , 'treat as noise per user',C(10/(1+(K-1)*10)),'sum',K*C(10/(1+(K-1)*10)), 'TDMA sum',C(10*K)/K*K if False else C(10*K))
# gaussian BC
P=10.;N1=1.;N2=4.
for a in [0,0.2,0.5,0.8,1]:
    print('BC alpha',a,C(a*P/N1),C((1-a)*P/(a*P+N2)))
print('C1',C(P/N1),'C2',C(P/N2))
# BSC BC
p1,p2=0.05,0.2
cs=lambda a,p:a*(1-p)+(1-a)*p
for a in [0,0.05,0.1,0.2,0.5]:
    print('BSC a',a,h(cs(a,p1))-h(p1),1-h(cs(a,p2)))
print('C1',1-h(p1),'C2',1-h(p2))
