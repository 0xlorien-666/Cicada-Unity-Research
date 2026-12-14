import zipfile,json,numpy as np,sympy as s,itertools
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array(list(s.primerange(2,110))); j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); v=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); assert len(v)==308
r,c=np.indices((14,22)); d=np.minimum.reduce([r,c,13-r,21-c]).ravel(); E=[0,1,12,17,28]; masks=[[3],[20],[3,20],E+[3,20]]
print('O,L',gp[3],gp[20]);print('word literal',[(w,sum(gp[[{'H':8,'O':3,'L':20,'W':7}[c] for c in w]]),sum({'H':8,'O':3,'L':20,'W':7}[c] for c in w)) for w in ['HOLLOW','HOOW','HLLW','HW']]); print('actual heading indices',v[:9]);
for k,a in [('54',v[:232]),('55',v[232:]),('all',v)]+[(str(k+1),v[d==k]) for k in range(7)]:
 print(k,'O,L',sum(a==3),sum(a==20),[(len(b:=a[~np.isin(a,e)]),sum(gp[b]),sum(b)) for e in masks]);
print('literal consecutive patterns',[(p,[i+1 for i in range(len(v)-len(p)+1) if tuple(v[i:i+len(p)])==p]) for p in [(3,20,20,3),(3,3),(20,20)]])
# Compare O,L to all unordered nonexceptional pairs; fixed overall frequencies, not independent trials.
pairs=list(itertools.combinations([i for i in range(29) if i not in E],2)); freq=np.bincount(v,minlength=29); f55=np.bincount(v[232:],minlength=29)
print('all ordinary pairs',len(pairs),'remove18',sum(freq[a]+freq[b]==18 for a,b in pairs),'remove18 and one in p55',sum(freq[a]+freq[b]==18 and f55[a]+f55[b]==1 for a,b in pairs),'one in p55',sum(f55[a]+f55[b]==1 for a,b in pairs))
# Fixed ring checksum search over all rings; shuffle non-F within pages, keep previously discovered sixth ring fixed.
N=100000; rng=np.random.default_rng(55); groups=[np.flatnonzero((np.arange(308)<232)&(v!=0)&(d!=5)),np.flatnonzero((np.arange(308)>=232)&(v!=0)&(d!=5))]; M=np.stack([d==k for k in range(7)],axis=1).astype(int);weights=np.arange(29);weights[[3,20]]=0; wgp=gp.copy();wgp[[3,20]]=0
C=np.zeros(6,int)
for _ in range(N//1000):
 b=np.tile(v,(1000,1))
 for ids in groups:b[:,ids]=rng.permuted(b[:,ids],axis=1)
 ix=weights[b]@M;g=wgp[b]@M
 C += [(ix[:,1]==809).sum(),(ix==809).any(1).sum(),(np.isin(ix,[809,919])).any(1).sum(),(g[:,4]==1600).sum(),((ix[:,1]==809)&(g[:,4]==1600)).sum(),((b[:,d==5]==3)|(b[:,d==5]==20)).any(1).sum()]
print('conditional controls N',N,'ring2 ix809, any ix809, any ix809/919, ring5 GP1600, joint, frozen ring6 any O/L',C)
print('phi/pi verification',[(n,int(s.primepi(s.totient(n))),int(s.totient(s.primepi(n)))) for n in [3186,2830,1658,1721,1467,1729,919]])
