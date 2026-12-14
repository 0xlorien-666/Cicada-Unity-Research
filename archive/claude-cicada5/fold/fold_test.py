"""Test the PDF's 'folding' hypothesis: 14 Klein-four groups {i, 55-i, i+28, 27-i} (mod 56).
Overlay pages as 2-D grids (rows = transcribed lines). Each page may be flipped H (reverse each line),
V (reverse line order) or both. Combine overlaid cells as signed sums mod 29 (pairs and quads).
If folding is meaningful, some overlay should give English-like statistics (IoC ~1.6-1.8 instead of 1.0).
Null model: the same procedure on 2000 random page groupings."""
import sys,itertools,random,numpy as np; sys.path.insert(0,'..')
from gp import ioc, segments; from fast import qs; from load_pages import pages
P=pages(); U=list(range(56))
def orient(lines,o):
    L=[l[::-1] for l in lines] if o&1 else [list(l) for l in lines]
    return L[::-1] if o&2 else L
def overlay(grids,signs):
    R=min(len(g) for g in grids); out=[]
    for r in range(R):
        C=min(len(g[r]) for g in grids)
        for c in range(C): out.append(sum(s*g[r][c] for s,g in zip(signs,grids))%29)
    return out
def best_for(group):
    best=(0,None)
    base=[P[n]["lines"] for n in group]
    k=len(group)
    for os_ in itertools.product(range(4),repeat=k-1):
        grids=[orient(base[0],0)]+[orient(b,o) for b,o in zip(base[1:],os_)]
        for signs in itertools.product((1,-1),repeat=k-1):
            v=overlay(grids,(1,)+signs)
            if len(v)<60: continue
            i=ioc(v)
            if i>best[0]: best=(i,(group,(0,)+os_,(1,)+signs,len(v)))
    return best
if __name__=='__main__':
    groups=[]; seen=set()
    for i in U:
        g=tuple(sorted({i,55-i,(i+28)%56,(27-i)%56}))
        if g not in seen: seen.add(g); groups.append(g)
    print("groups:",groups)
    res=[best_for(g) for g in groups]
    for r in res: print(round(r[0],3),r[1])
    random.seed(5); null=[best_for(tuple(random.sample(U,4)))[0] for _ in range(300)]
    print("null (random quads) best-IoC: mean %.3f  95th pct %.3f  max %.3f"%(np.mean(null),np.percentile(null,95),max(null)))
    print("Klein groups best-IoC: mean %.3f max %.3f"%(np.mean([r[0] for r in res]),max(r[0] for r in res)))
    # pairs inside the groups
    pr=[]
    for g in groups:
        for a,b in itertools.combinations(g,2): pr.append(best_for((a,b)))
    nullp=[best_for(tuple(random.sample(U,2)))[0] for _ in range(1000)]
    print("pairs in groups: max %.3f | random pairs 95th %.3f max %.3f"%(max(p[0] for p in pr),np.percentile(nullp,95),max(nullp)))
    print("top pairs:",sorted(pr,key=lambda p:-p[0])[:3])
    eng=[28-x for x in segments()[0]]+[ (28-x+3)%29 for x in segments()[3]]
    print("reference IoC of solved English in rune space: %.3f"%ioc(eng))
