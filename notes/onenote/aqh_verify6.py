# aqh verification part 6: feed value model example and funnel cost
import numpy as np
items=["A","B","C","D"]
pl=np.array([0.10,0.04,0.12,0.02]);ps=np.array([0.010,0.030,0.004,0.001]);t=np.array([6,25,10,18]);ph=np.array([0.002,0.001,0.030,0.0005]);T0=30
for w in [(1,0,0,0),(1,5,1,50),(1,5,1,500),(0.2,10,3,100)]:
    v=w[0]*pl+w[1]*ps+w[2]*t/T0-w[3]*ph
    print(w,np.round(v,4),"rank",[items[i] for i in np.argsort(-v)])
print("light ranker ms",2000*0.05,"heavy serial ms",200*2,"funnel total ms",5+2000*0.05+200*2,"heavy on 1e5 serial ms",1e5*2)
