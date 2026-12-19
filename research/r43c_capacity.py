"""R43c: retrospective alignment controls for permutation capacity."""
import json,re,math,sys,hashlib
from pathlib import Path
from collections import Counter
import numpy as np
D=json.loads(Path(sys.argv[1]).read_text()); T=json.loads(Path(sys.argv[2]).read_text())[1]
assert hashlib.sha256(json.dumps(T,sort_keys=True).encode()).hexdigest()=='fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34'
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
F=[math.factorial(i)for i in range(32)]
def seq(s):return np.array([A.index(c)for c in s if c in A],dtype=np.int64)
def groups(pages):
    return [q for s in re.split('[-.]',''.join(p['text']for p in pages))if len(q:=seq(s))]
def multspace(q):return F[len(q)]//math.prod(F[v]for v in Counter(q).values())
def cap(g):return (math.prod(multspace(q)for q in g)-1).bit_length()
G=groups(D['007_sign_post_cross']['data']['pages']);x=np.concatenate(G);L=np.cumsum([len(q)for q in G])[:-1]
assert len(G)==158 and len(x)==729 and cap(G)==1031
def calc(a):return cap(np.split(a,L))
def stats(v):
    v=np.array(v); print('n',len(v),'equal1031',sum(v==1031),'equal1033',sum(v==1033),'<=1031',sum(v<=1031),'within2 of1033',sum(abs(v-1033)<=2),'min/median/max',np.quantile(v,[0,.5,1]).tolist())
stats([calc(np.roll(x,j))for j in range(1,len(x))])
p0,p1,p2=np.split(x,[262,528]);rng=np.random.default_rng(4330)
stats([calc(np.concatenate([np.roll(p,int(rng.integers(len(p))))for p in [p0,p1,p2]]))for j in range(5000)])
for k in D:
    g=groups(D[k]['data']['pages']); print('section capacity',k,'runecount',sum(map(len,g)),'groups',len(g),'bits',cap(g))
for p in D['007_sign_post_cross']['data']['pages']:
    g=groups([p]);print('per physical page, partial groups',p['number'],'groups',len(g),'bits',cap(g))
g=groups([p for p in T['pages']if p['number']in (49,50,51)]);print('tag-side groups',len(g),'runes',sum(map(len,g)),'bits',cap(g))
