"""Where do the lag-11 / +15 hits sit? Runs of consecutive hits would mean copied stretches (c_i = c_{i-11}+15
for a block); scattered single hits mean a low-rate rule. Also position-in-page profile, odd vs even pages."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
P=lp2_pages(); runs={0:[],1:[]}; pos={0:[],1:[]}; ex={0:0,1:0}
for p in range(56):
    x=np.asarray(P[p]['runes'])
    if len(x)<46: continue
    h=((x[11:]-x[:-11])%29==15); idx=np.where(h)[0]+11
    pos[p%2]+= list(idx/len(x)); ex[p%2]+=h.sum()-len(h)/29
    # run lengths
    r=0
    for v in h:
        if v: r+=1
        elif r: runs[p%2].append(r); r=0
    if r: runs[p%2].append(r)
for k in (0,1):
    rl=np.bincount(runs[k]); print(['even','odd'][k],'pages: hits',sum(runs[k]),'excess over 1/29: %.1f'%ex[k],'| run-length counts',dict(enumerate(rl)) )
    print('   position-in-page deciles:',np.histogram(pos[k],bins=10,range=(0,1))[0])
