"""Is ChatGPT's 'lag-11 +15 depends on page parity' (odd 4.63 % vs even 3.12 %) a page effect, or one section's
known key program showing through? Count (c_i - c_{i-11}) mod 29 == 15 within pages, per page, grouped by section."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
P=lp2_pages(); SEC=[(0,2,'Cross'),(3,7,'Spirals'),(8,14,'Branches'),(15,22,'Mobius'),(23,26,'Mayfly'),(27,32,'Wing tree'),
    (33,39,'Cuneiform'),(40,53,'Spiral branches'),(54,55,'Hollow')]
tot={0:[0,0],1:[0,0]}; rows=[]
for a,b,name in SEC:
    acc={0:[0,0],1:[0,0]}
    for p in range(a,b+1):
        if p not in P: continue
        x=np.asarray(P[p]['runes']); 
        if len(x)<12: continue
        h=((x[11:]-x[:-11])%29==15).sum(); n=len(x)-11
        acc[p%2][0]+=h; acc[p%2][1]+=n; tot[p%2][0]+=h; tot[p%2][1]+=n
    rows.append((name,acc))
    f=lambda v: f'{v[0]:3d}/{v[1]:5d} = {100*v[0]/max(v[1],1):.2f}%'
    print(f'{name:16s} even pages {f(acc[0])}   odd pages {f(acc[1])}')
print('ALL             even',tot[0],'%.2f%%'%(100*tot[0][0]/tot[0][1]),' odd',tot[1],'%.2f%%'%(100*tot[1][0]/tot[1][1]))
ex={0:[tot[0][0]-rows[6][1][0][0],tot[0][1]-rows[6][1][0][1]],1:[tot[1][0]-rows[6][1][1][0],tot[1][1]-rows[6][1][1][1]]}
print('without Cuneiform: even %.2f%%  odd %.2f%%'%(100*ex[0][0]/ex[0][1],100*ex[1][0]/ex[1][1]))
from scipy.stats import fisher_exact
print('Fisher p without Cuneiform: %.3f'%fisher_exact([[ex[0][0],ex[0][1]-ex[0][0]],[ex[1][0],ex[1][1]-ex[1][0]]])[1])
