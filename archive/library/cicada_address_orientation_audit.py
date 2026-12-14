import numpy as np, pandas as pd, zipfile, json, hashlib, re
from itertools import product
from pathlib import Path
from sympy import primerange
R=Path(__file__).parent
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:
 d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
 good=set(map(tuple,json.loads(z.read('cicada5/geom/good_lines.json'))))
 report=z.read('cicada5/geom/gm.out').decode()
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=np.array(list(primerange(2,10000))); T=(P-1)%29
# Only accept consecutive reliable lines beginning at line zero; preserve true indices.
prefix={}
for p,q in d.groupby('page'):
 v=[]
 for l,g in q.groupby('line'):
  if l!=len(v) or (p,l) not in good or not np.array_equal(g.pos,np.arange(len(g))):break
  v.append(g.rune.to_numpy())
 prefix[p]=np.concatenate(v) if v else np.array([],int)
print('verified-prefix lengths and F positions for dot pages:')
for p in (7,23,56,57):
 v=prefix[p]; print(p,len(v),np.flatnonzero(v==0).tolist(), 'rune at page index',int(v[p]) if p<len(v) else 'unavailable')
print('unsolved exact zero-based page address:')
for off in (-1,0,1):
 x=[(p,int(v[p+off])) for p,v in prefix.items() if p<56 and 0<=p+off<len(v)]
 print('offset',off,'eligible',len(x),'F hits',[p for p,i in x if i==0])
# Known p56: verify exact ciphertext against archived hash, then use documented skip.
c=d[d.page==56].rune.to_numpy(); assert hashlib.sha256(''.join(A[i] for i in c).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
active=np.arange(len(c))!=56; k=T[:active.sum()]; cc=c[active]; ref=(cc-k)%29
print('F interrupt adjacent prime ordinals / values / shifts',[(i,int(P[i-1]),int(T[i-1])) for i in (55,56,57,58)])
print('known F index 56: physical ordinal 57, active step before/after',int(active[:56].sum()),int(active[:57].sum()))
# Build alphabet from row-major 29 runes plus single blank. Transform grid and then read nonblank cells.
def perm(n,m,blank,orient):
 g=np.insert(np.arange(29),blank,-1).reshape(n,m)
 if 'H' in orient:g=g[:,::-1]
 if 'V' in orient:g=g[::-1,:]
 order=g.ravel();order=order[order>=0]
 return np.argsort(order),order
# In the reflected alphabet coordinates, subtract the ordinary prime shift (or add it, allowing sign reversal).
res=[]
for n,m in [(5,6),(6,5)]:
 for blank,ori,sign in product(range(30),['H','V','HV'],[-1,1]):
  f,inv=perm(n,m,blank,ori); out=inv[(f[cc]+sign*k)%29]
  res.append((n,m,blank,ori,sign,int((out[:42]==ref[:42]).sum()),int((out[42:]==ref[42:]).sum()),int((out==ref).sum())))
for ori in ['H','V','HV']:
 group=[r for r in res if r[3]==ori]; best=max(r[-1] for r in group); train=max(r[-3] for r in group); held=[r[-2] for r in group if r[-3]==train]; print('orientation',ori,'trials',len(group),'best total',best,'best training',train,'held-out range',min(held),max(held),'exact count',sum(r[-1]==84 for r in group))
print('distinct alphabet maps',len({tuple(perm(n,m,b,o)[0]) for n,m,b,o,_,_,_,_ in res}))
print('exact models examples',[r for r in res if r[-1]==84][:10])
# Group composition in absolute page coordinates from prior measured archive (not remeasured from scans).
h=2400.6268; v=3674.0184; delta=419.3576
print('HV and VH y-intercepts',v-delta,v+delta,'difference',2*delta,'H squared displacement',-2*delta)
# Confirm shape-centered reflections do commute; global transformations do not.
# Approximate dot centers read from archived rendered plot (not original scans).
# Image coordinates preserve the plot aspect ratio. Compare five F centers to five dots with
# translation, rotation, uniform scaling, reflection and all 120 correspondences allowed.
from itertools import permutations
Q=np.array([[852,358],[880,349],[858,381],[917,386],[941,378]],float)
q=d[d.page==56]; XY=np.c_[(q.x0+q.x1)/2,(q.y0+q.y1)/2]; F=np.flatnonzero(c==0)
print('p56 F glyph centers',XY[F].tolist())
per=np.array(list(permutations(range(5))))
def unit(x):
 z=x[...,0]+1j*x[...,1];z=z-z.mean(axis=-1,keepdims=True);return z/np.sqrt((abs(z)**2).sum(axis=-1,keepdims=True))
u=unit(Q)
refs=np.r_[u[per],u.conj()[per]]
def score(x):
 v=unit(x);return np.abs(v@refs.conj().T).max(axis=-1)
obs=score(XY[F][None])[0]
rng=np.random.default_rng(3301);scores=[]
for _ in range(20):
 inds=np.argpartition(rng.random((500,len(XY))),5,axis=1)[:,:5]; scores.extend(score(XY[inds]))
scores=np.array(scores)
print('five F vs five dots best normalized similarity',round(obs,6),'controls >= observed',int((scores>=obs-1e-12).sum()),'of',len(scores),'control median',round(float(np.median(scores)),6))
