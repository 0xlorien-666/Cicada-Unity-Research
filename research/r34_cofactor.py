"""R34. Give the root of a pinned cicada_tools checkout as argument 1."""
import hashlib
import itertools
import json
from pathlib import Path
import re
import sys

import numpy as np

root = Path(sys.argv[1]) / "liber_primus"
pages = []
for section in range(7, 18):
    source = next(root.glob(f"{section:03d}_*/section.json"))
    pages.extend(json.loads(source.read_text(encoding="utf-8"))["pages"])
digest = hashlib.sha256(json.dumps(pages, sort_keys=True).encode()).hexdigest()
assert digest == "afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d"
import math
ab = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
gp = np.array([n for n in range(2,110) if all(n%d for d in range(2,math.isqrt(n)+1))])
def words(group):
    text = ''.join(p['text'] for p in group).replace('\n','').replace('<','').replace('>','')
    matches = list(re.finditer('[ᚠ-᛿]+',text))
    values = [np.array([ab.index(c) for c in m[0]]) for m in matches]
    dots = np.array([int(m.start()>0 and text[m.start()-1]=='.') for m in matches])
    return values,dots

def det(v):
    a,b,c,d,e,f,g,h,i = np.asarray(v).T
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def windows(y,n):
    return np.lib.stride_tricks.sliding_window_view(y,n)

v,dots = words(pages[:3])
w = v[83:92]
A = np.array([x.sum() for x in w]).reshape(3,3)
def moment(y):
    return y @ np.arange(len(y))

def cof(a):
    return det(a+np.eye(9,dtype=int))-det(a)

# Mask all seven runes at the known location before deriving the targets.
masked = [u if j!=3 else np.zeros(7,dtype=int) for j,u in enumerate(w)]
a = np.array([s.sum() for s in masked])
m = np.array([moment(s) for s in masked])
c31 = cof(a)[6]
prime_target = -c31-1
sums = [t for t in range(197) if (det(a)+cof(a)[3]*t)%729==0]
assert sums==[111]
a[3]=sums[0]
c=cof(a)
moments=[t for t in range(589) if (c@m+c[3]*t-c31)%729==0]
print("Masked index, GP, weighted index",sums,prime_target,moments)
assert prime_target==419 and moments==[345]
print("Constant and coefficient",c@m,c[3])
m[3]=moments[0]
print("Derivative",c@m,"cofactor",c31)
# Independent polynomial check via the six signed products.
poly = np.zeros(sum(map(len,w))+1,dtype=np.int64)
for perm in itertools.permutations(range(3)):
    term = np.array([1])
    for j,k in enumerate(perm):
        term = np.convolve(term,w[3*j+k])
    inv=sum(perm[j]>perm[k] for j,k in itertools.combinations(range(3),2))
    poly[:len(term)]+=(-1)**inv*term
assert poly.sum()==det(a) and moment(poly)==c@m
for prefix in [(11,26),(13,24),(24,13),(26,11)]:
    y=np.r_[prefix,w[3][2:]]
    slope=c@m+c[3]*(moment(y)-m[3])
    print(prefix,y.sum(),gp[y].sum(),moment(y),slope%729)
for p in itertools.permutations(range(3)):
    ordered=A[:,p].ravel()
    cc=cof(ordered)
    print(p,cc[6],gp[w[3+p[0]]].sum(),cc@m.reshape(3,3)[:,p].ravel()%729)

# Exact count of ordered seven-rune strings via left and right partial sums.
def parts(i,j):
    block=np.indices([29]*(j-i),dtype=np.int64).reshape(j-i,-1).T
    return block.sum(1),gp[block].sum(1),block@np.arange(i,j),gp[block]@np.arange(i,j)

left,right=parts(0,3),parts(3,7)
def count(targets):
    u=0
    z=0
    mask=np.ones(len(right[0]),bool)
    for i,t in enumerate(targets):
        base=max(t,int(left[i].max()))+1
        u=u*base+left[i]
        z=z*base+t-right[i]
        mask &= right[i]<=t
    u.sort()
    return int((u.searchsorted(z[mask],side='right')-u.searchsorted(z[mask])).sum())

targets=[sums[0],prime_target,moments[0]]
assert count(targets[:2])==7387590 and count(targets)==49765
print("Dual totals, plus moment",count(targets[:2]),count(targets))
perms=np.array(list(itertools.permutations(w[3])))
print("Permutations satisfying index moment",sum(perms@np.arange(7)==345))
print("If also given the actual GP moment (oracle)",count(targets+[moment(gp[w[3]])]))

# Full scan of the pinned 11 sections, with no cross-section windows.
hits=np.zeros(6,int)
for sec in range(7,18):
    group=json.loads(next(root.glob(f"{sec:03d}_*/section.json")).read_text(encoding="utf-8"))['pages']
    vals,_=words(group)
    aa=windows(np.array([u.sum() for u in vals]),9)
    hh=windows(np.array([moment(u) for u in vals]),9)
    bb=windows(np.array([gp[u].sum() for u in vals]),9)
    cc=np.column_stack([det(aa+r)-det(aa) for r in np.eye(9,dtype=int)])
    dn=det(aa)%729==0
    pn=cc[:,6]+1==-bb[:,3]
    mn=((cc*hh).sum(1)-cc[:,6])%729==0
    hits += [len(aa),dn.sum(),pn.sum(),mn.sum(),(pn&mn).sum(),(dn&pn&mn).sum()]
    for i in np.flatnonzero(dn):
        print("det hit",sec,i+1,bool(pn[i]),bool(mn[i]))
print("windows,det,prime,moment,prime+moment,all",hits)

# Conditional on the nine rune multisets, hence all nine index and GP sums.
rng=np.random.default_rng(3301)
n=100000
slopes=0
for j,s in enumerate(w):
    shuffled=rng.permuted(np.broadcast_to(s,(n,len(s))),axis=1)
    slopes+=c[j]*(shuffled@np.arange(len(s)))
for t in [[c31],c,np.r_[c,-c]]:
    print("Null hits",len(t),np.isin(slopes%729,np.asarray(t)%729).sum())
