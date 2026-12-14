# One targeted test from the image 32 grid lead: 16-term keys from the grid, not a search.
import numpy as np, lp, random
from solved_methods import sc, T
S=lp.load()
G=[[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]]
spiral_pos=[(1,1),(1,2),(2,2),(2,1),(2,0),(1,0),(0,0),(0,1),(0,2),(0,3),(1,3),(2,3),(3,3),(3,2),(3,1),(3,0)]
P=[2,3,5,7,13,23,43,79,149,263,463,829,1481,2593,4507,7817]
orders={'spiral':spiral_pos,'rows':[(r,c) for r in range(4) for c in range(4)]}
def vals(order,kind):
    out=[]
    for (r,c) in order:
        g=G[r][c]; p=abs(3301-g) if g!=3299 or True else 2
        p=P[spiral_pos.index((r,c))]
        out.append({'grid':g,'prime':p,'phi':p-1}[kind])
    return out
def dec(c,key,sign,skip):
    out=[];j=0
    for x in c:
        if skip and x==0: out.append(0); continue
        out.append((x-sign*key[j%len(key)])%29); j+=1
    return out
for si in [10,11]:
    c=S[si]['runes']; res=[]
    for on,o in orders.items():
        for kind in ['grid','prime','phi']:
            k=vals(o,kind)
            for sign in [1,-1]:
                for skip in [0,1]:
                    p=dec(c,k,sign,skip); res.append((sc(p),on,kind,sign,skip,T(p)[:40]))
    rnd=[sc(dec(c,[random.randrange(29) for _ in range(16)],1,0)) for _ in range(500)]
    m,s=np.mean(rnd),np.std(rnd)
    res.sort(reverse=True)
    print('section',si,len(c),'random 16-keys mean',round(m,3),'sd',round(s,3),'max',round(max(rnd),3))
    for r in res[:4]: print(' ',round(r[0],3),'z',round((r[0]-m)/s,1),r[1:])
