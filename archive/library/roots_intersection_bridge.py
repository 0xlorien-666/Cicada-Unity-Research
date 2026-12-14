import numpy as np, zipfile,json,itertools,collections
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/009_roots/section.json')))) if any(n.endswith('/009_roots/section.json') for n in z.namelist()) else json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9)))
pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']]; R=np.concatenate(pages);N=len(R);pos=np.arange(N);pageno=np.repeat(np.arange(7),[len(p) for p in pages]); rng=np.random.default_rng(241729)
# Construct class labels by sixth-root cosets, sorted by least element. Zero is separate.
qs=(7,13,19); cls=[]
for q in qs:
 H={i for i in range(1,q) if pow(i,6,q)==1}; remain=set(range(1,q)); groups=[{0}]
 while remain:
  a=min(remain); g={a*h%q for h in H}; groups.append(g);remain-=g
 c=np.zeros(q,int)
 for j,g in enumerate(groups):c[list(g)]=j
 cls.append(c);print('modulus',q,'classes',list(map(sorted,groups)))
# Insertion into cycle notation: digit 0 creates a new cycle, digit d inserts next element after d-1.
def perm(t):
 p=[0]
 for j,d in enumerate(t,1):
  if d==0:p.append(j)
  else:
   k=d-1;p.append(p[k]);p[k]=j
 return tuple(p)
def cycles(p):
 seen=set();n=0
 for j in range(4):
  if j not in seen:
   n+=1
   while j not in seen:seen.add(j);j=p[j]
 return n
pairs=list(itertools.combinations(range(4),2));trip=list(itertools.product(range(2),range(3),range(4)));P=[perm(t) for t in trip];assert len(set(P))==24
# Pair and state label: first two images select an ellipse pair; ordering bits select its four points.
def key(p):return pairs.index(tuple(sorted(p[:2])))*4+2*(p[0]>p[1])+(p[2]>p[3])
K=np.array([key(p) for p in P]);assert len(set(K))==24
print('orbit-size distribution by permutation cycle count',collections.Counter((cycles(p),6**sum(x!=0 for x in t)) for t,p in zip(trip,P)))
print('pair by cycles table',np.array([[sum(key(p)//4==j and cycles(p)==k for p in P) for k in (4,3,2,1)] for j in range(6)]).tolist())
# Fit measured ellipse and determine pair intersection radii and unique locations.
pts=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])
u=(pts-pts.mean(0))/400;x,y=u.T;_,_,vt=np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)]);a,b,c,e,f,g=vt[-1];Q=np.array([[a,b/2],[b/2,c]]);l=np.array([e,f]);center=-np.linalg.solve(Q,l)/2;k=-(center@Q@center+l@center+g);M=Q/k/400**2
rot=lambda t:np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
Ms=[rot(t)@M@rot(t).T for t in np.arange(4)*np.pi/4]; allpts=[]
for i,j in pairs:
 D=Ms[i]-Ms[j];phase=np.arctan2(D[0,1],(D[0,0]-D[1,1])/2);p=[]
 for s in [-1,1]:
  t=(phase+s*np.pi/2)/2;v=np.array([np.cos(t),np.sin(t)]);w=v/np.sqrt(v@Ms[i]@v);p.extend([w,-w])
 allpts.extend(p);print('ellipse pair',i,j,'radii',np.round(np.linalg.norm(p,axis=1),3).tolist())
assert len(np.unique(np.round(allpts,4),axis=0))==24
# Ordinary rune group and Klein-state bits, identity / inversion / negation / both
rune=np.full(29,-1);i=0
for a in range(1,29):
 iv=pow(a,-1,29); o=[a,iv,-a%29,-iv%29]
 if len(set(o))==4 and rune[a]<0:
  rune[o]=np.arange(4)+i*4;print('rune group',i,o);i+=1
assert i==6
labels=[];raw=[]
for origin in (0,1):
 n=pos-origin; lab=np.array([c[n%q] for c,q in zip(cls,qs)]); ix=(lab[0]*3+lab[1])*4+lab[2];raw.append(ix);labels.append(K[ix]);print('origin',origin,'orbit counts',np.bincount(ix,minlength=24).tolist())
labels=np.array(labels);raw=np.array(raw)
# Compare fixed bijection: exact, ellipse pair, two state bits. Then learn arbitrary 24-label and 6-group mapping on alternating pages; evaluate withheld pages.
def stat(v):
 r=rune[v];good=r>=0;out=[]
 for lab in labels:
  out.extend([np.sum(good&(lab==r)),np.sum(good&(lab//4==r//4)),np.sum(good&(lab%4==r%4))])
  for fold in (0,1):
   train=(pageno%2==fold)&good;test=(pageno%2!=fold)&good
   for gsize in (24,6):
    a,b=(lab,r) if gsize==24 else (lab//4,r//4)
    C=np.bincount(a[train]*gsize+b[train],minlength=gsize*gsize).reshape(gsize,gsize);rr,cc=linear_sum_assignment(C,maximize=True);mapping=np.empty(gsize,int);mapping[rr]=cc;out.append(np.sum(mapping[a[test]]==b[test]))
 return np.array(out)
obs=stat(R);B=3000;null=[];ids=[np.flatnonzero((pageno==p)&(R!=0)) for p in range(7)]
# Test the 809 edge signal split by number of active CRT coordinates, and by all six nonzero-coordinate classes.
dest=(1+809*(pos-1))%N;edge=pos!=dest;ix=raw[1];active=np.array([sum(v!=0 for v in t) for t in trip]);strata=active[ix];group=np.where(strata==3,ix,0);full=np.unique(group)[1:]; cats=[strata==s for s in (1,2,3)]+[group==g for g in full];cat=np.array(cats)&edge

def edge_stats(v):return (cat@((v==v[dest])&(v!=0)).astype(int))
E=edge_stats(R);E0=[]
for b in range(B):
 v=R.copy()
 for g in ids:v[g]=rng.permutation(v[g])
 null.append(stat(v));E0.append(edge_stats(v))
null=np.array(null);E0=np.array(E0)
print('mapping metrics per origin: fixed exact,pair,bits, alternating holdout 24,6,24,6')
print('observed',obs.tolist());print('null means',np.round(null.mean(0),2).tolist());print('upper tails',np.sum(null>=obs,axis=0).tolist(),'of',B)
zz=(obs-null.mean(0))/null.std(0);zn=(null-null.mean(0))/null.std(0);print('mapping family maximum z',zz.max(),'null >=',sum(zn.max(1)>=zz.max()),'of',B)
print('809 edge strata 1,2,3 active CRT; then six fully active classes',E.tolist(),'sum first3',E[:3].sum());print('edge expected',E0.mean(0).round(3).tolist(),'upper tails',sum(E0>=E).tolist(),'of',B);print('edge counts available',cat.sum(1).tolist())
# Conditional on observed match count, whether concentration differs from a page-inventory null; use conditional multinomial approximation.
for q in qs:print('809 CRT coordinate action',q,809%q)
