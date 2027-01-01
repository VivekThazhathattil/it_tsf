import numpy as np, figstyle as fs, matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(4.6,4.4))
cols=['k','r','b']; mk=['o','s','^']
for x in range(9):
    for y in range(9):
        d=(y-x+4)%9-4
        if abs(d)<=1: ax.plot(x,y,marker=mk[x%3],color=cols[x%3],ms=6)
        else: ax.plot(x,y,'.',color='0.8',ms=3)
# check unique: for each y and each bin, count candidates
for y in range(9):
    for b in range(3):
        c=[x for x in range(9) if abs((y-x+4)%9-4)<=1 and x%3==b]; assert len(c)==1
ax.plot([],[],'ko',label='bin 0 ($x \\mathrm{mod}\\, 3=0$)');ax.plot([],[],'rs',label='bin 1');ax.plot([],[],'b^',label='bin 2');ax.plot([],[],'.',color='0.8',label='probability 0')
ax.set_xlabel('$x$ (probe 1 level, encoder sends only $x\\mathrm{mod}\\, 3$)');ax.set_ylabel('$y$ (probe 2 level, known at decoder)');ax.set_xticks(range(9));ax.set_yticks(range(9));ax.set_ylim(-0.7,9.5);ax.legend(fontsize=7,loc='upper center',ncol=2)
fs.save(fig,'ch17_bins',params=dict(alphabet=9,window=3))
