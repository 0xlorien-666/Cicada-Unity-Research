"""Hollow 'x(-2) at displacement 88' (14 Dec handoff): check the 13 listed one-based addresses, then put the
relation in context: all multipliers m, all displacements d, whole 308-rune Hollow stream, with and without the
reported 14x22 / ring-3 core restriction."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
P=lp2_pages(); h=np.concatenate([P[54]['runes'],P[55]['runes']]); n=len(h)
ad=[72,82,95,100,103,105,106,121,127,128,129,138,145]
for m in (27,14):
    ok=[(a,int(h[a-1]),int(h[a+87])) for a in ad]
    print(f'm={m}: later == m*earlier at listed pairs:',sum((y-m*x)%29==0 for _,x,y in ok),'/13 | earlier == m*later:',sum((x-m*y)%29==0 for _,x,y in ok),'/13')
# core mask: 14 rows x 22 cols row-major, drop 3 outer rings -> rows 3..10, cols 3..18
core=np.zeros(n,bool)
for a in range(n):
    r,c=divmod(a,22)
    if 3<=r<=10 and 3<=c<=18: core[a]=True
print('core size',core.sum(),'| listed earlier addresses in core:',all(core[a-1] for a in ad),'| later (+88) in core:',all(core[a+87] for a in ad))
def scan(mask):
    best=[]
    for d in range(1,n):
        a=np.arange(n-d); a=a[mask[a]&mask[a+d]]
        if len(a)<20: continue
        x,y=h[a],h[a+d]
        for m in range(1,29):
            k=int(((y-m*x)%29==0).sum()); best.append((k,len(a),d,m))
    return best
for lab,mask in [('core only',core),('whole Hollow',np.ones(n,bool))]:
    B=scan(mask); B.sort(key=lambda t:-t[0]/t[1]+0)
    r=[t for t in B if t[2]==88 and t[3]==27][0]
    from scipy.stats import binom
    pv=[binom.sf(k-1,N,1/29) for k,N,_,_ in B]; i=int(np.argmin(pv))
    rank=sum(1 for q in pv if q<=binom.sf(r[0]-1,r[1],1/29))
    print(f'{lab}: d=88,m=-2 -> {r[0]}/{r[1]} pairs (exp {r[1]/29:.1f}), binomial p {binom.sf(r[0]-1,r[1],1/29):.2e}, rank {rank} of {len(B)} (d,m) cells; best cell d={B[i][2]} m={B[i][3]} {B[i][0]}/{B[i][1]} p {pv[i]:.2e}; Bonferroni on best: {min(1,pv[i]*len(B)):.3f}')
