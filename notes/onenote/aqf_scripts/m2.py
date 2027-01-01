import numpy as np
x=np.linspace(-10,10,8001);dx=x[1]-x[0]
g=lambda m,s:np.exp(-(x-m)**2/(2*s*s))/(s*np.sqrt(2*np.pi))
pc=0.7*g(-0.8,0.3)+0.3*g(0.8,0.3)          # class c: majority style left (70%), minority right (30%)
pu=(pc+g(-4,0.5)+g(1.6,0.6))/3
for w in [0,1,2,4,8]:
    lq=(1+w)*np.log(pc+1e-300)-w*np.log(pu+1e-300); q=np.exp(lq-lq.max()); q/=q.sum()*dx
    left=q[x<0].sum()*dx; ent=-(q*np.log(q+1e-300)).sum()*dx
    print('M4 w',w,'P(minority right style)',round(1-left,4),'entropy',round(ent,3),'mass near class-c support',round(q[np.abs(x)<2].sum()*dx,4))
