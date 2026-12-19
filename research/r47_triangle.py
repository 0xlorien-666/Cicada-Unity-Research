import numpy as np
from itertools import combinations
from pathlib import Path
import sys, hashlib
source=Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(f"blob {len(source)}\0".encode()+source).hexdigest()=="4ba23d8d01a8fefbc2c66fb8330404789214d8c2"
from numpy.lib.stride_tricks import sliding_window_view
runes='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
pages=[np.array([runes.index(c) for c in p if c in runes]) for p in source.decode().split('%')[15:]]
assert len(pages)==58 and sum(map(len,pages[:56]))==12956
A=[()]+list(combinations(range(8),2)); B=[None]*29; B[0]=(); assert len({pow(2,e,29) for e in range(28)})==28
for e in range(28):
    a,b=e%7,e%4;x=pow(2,e,29);B[x]=tuple(sorted((7,a) if b==0 else ((a-b)%7,(a+b)%7)));assert pow(24,a,29)*pow(17,b,29)%29==x
assert sorted(A)==sorted(B)
for e in range(28):
    x=pow(2,e,29);a,b=e%7,e%4;assert B[x*24%29]==tuple(sorted((7,(a+1)%7) if b==0 else ((a+1-b)%7,(a+1+b)%7)));assert pow(x,-1,29)==pow(2,-e,29)
print('map B, index0..28',B)
def tables(M):
    masks=np.array([sum(1<<v for v in edge) for edge in M]); p=np.zeros((29,29),bool);t=np.zeros((29,29,29),bool)
    for i,j in combinations(range(1,29),2):
        p[i,j]=p[j,i]=bool(masks[i]&masks[j]);
    for i,j,k in combinations(range(1,29),3):
        if int(masks[i]|masks[j]|masks[k]).bit_count()==3:
            for a,b,c in ((i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)): t[a,b,c]=True
    assert p.sum()==28*12 and t.sum()==56*6
    return p,t
T=[tables(M) for M in [A,B]]
print('unconditional edge distinct probability shared vertex',12/27,'triangle closure',56/3276)
def windows(pages,w):
    q=np.concatenate([sliding_window_view(p,w) for p in pages if len(p)>=w]);return q[(q!=0).all(axis=1)&(np.sort(q,axis=1)[:,1:]!=np.sort(q,axis=1)[:,:-1]).all(axis=1)]
regions=[(windows(pages[:56],2),windows(pages[:56],3)),(windows(pages[:28],2),windows(pages[:28],3)),(windows(pages[28:56],2),windows(pages[28:56],3)),(windows(pages[57:],2),windows(pages[57:],3))]
def score(q,perm):
    p,t=q; p=perm[p];t=perm[t];return np.array([n for P,T in tables_list for n in [P[p[:,0],p[:,1]].sum(),T[t[:,0],t[:,1],t[:,2]].sum()]])
tables_list=T
for i,q in enumerate(regions):print('region',i,'denominators',list(map(len,q)),'observed Aadj,Atri,Badj,Btri',score(q,np.arange(29)))
# planted triangle on each map
for i,m in enumerate([A,B]):
    tri=np.array([m.index((0,1)),m.index((1,2)),m.index((0,2))]); P,Q=T[i]; assert Q[tuple(tri)] and P[tri[0],tri[1]] and P[tri[1],tri[2]]
obs=score(regions[0],np.arange(29));rng=np.random.default_rng(1033);null=np.array([score(regions[0],np.r_[0,rng.permutation(np.arange(1,29))]) for _ in range(4000)]); mu=null.mean(axis=0);sd=null.std(axis=0);z=(obs-mu)/sd;maxz=((null-mu)/sd).max(axis=1);print('null means',mu,'SD',sd,'obs z',z,'upper tails',((null>=obs).sum(axis=0)+1)/4001,'family positive max tail',(1+(maxz>=z.max()).sum())/4001)
