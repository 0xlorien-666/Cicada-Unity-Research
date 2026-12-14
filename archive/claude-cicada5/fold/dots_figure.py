"""Draw the three five-dot figures, normalised to page size, plus 7 flipped onto 23 and 56."""
import sys; sys.path.insert(0,'.')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from dots import dots
W,H=2400,3600
D={n:dots(n) for n in (7,23,56)}
fig,ax=plt.subplots(1,4,figsize=(13,4.6))
for a,(n,t) in zip(ax,[(7,"page 7"),(23,"page 23"),(56,"page 56 (solved 'end' page)")]):
    a.scatter(D[n][:,0],D[n][:,1],s=90,c='k'); a.set_title(t); a.set_xlim(0,W); a.set_ylim(H,0); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
a=ax[3]; p=D[7]
a.scatter(p[:,0],H-p[:,1]+75-0,s=260,facecolors='none',edgecolors='tab:red',label='7 flipped top↔bottom')
a.scatter(D[23][:,0],D[23][:,1],s=40,c='tab:red')
a.scatter(W+2-p[:,0],p[:,1]-419,s=260,facecolors='none',edgecolors='tab:blue',label='7 flipped left↔right')
a.scatter(D[56][:,0],D[56][:,1],s=40,c='tab:blue')
a.set_xlim(0,W); a.set_ylim(H,0); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); a.set_title("rings = page 7 flipped\nfilled = actual dots"); a.legend(fontsize=7,loc='center')
plt.tight_layout(); plt.savefig('five_dots_flips.png',dpi=110)
