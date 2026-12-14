import zipfile,json,re,itertools,collections,math
import numpy as np
from sympy import prime,isprime
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; G=np.array([int(prime(i+1)) for i in range(29)])
P={p['number']:p['text'] for n in sorted(x for x in z.namelist() if x.endswith('section.json'))[7:] for p in json.loads(z.read(n))['pages']}
W=[]
for p,t in sorted(P.items()):
 s=t.replace('\n','')
 for m in re.finditer('['+A+']+',s):
  if len(m.group())==3:
   r=tuple(A.index(c) for c in m.group()); W.append((p,1+sum(c in A for c in s[:m.start()]),r,int(G[list(r)].sum())))
perms=list(itertools.permutations(range(3)))
def audit(W):
 groups=collections.defaultdict(list)
 for p,k,r,v in W:
  if isprime(v):groups[v].append((p,k,r))
 comp=0; hits=[]
 for v,ws in groups.items():
  for (p,k,r),(q,l,s) in itertools.combinations(ws,2):
   if p==q:continue
   comp+=1
   if sorted(r)==sorted(s):hits.append((p,k,q,l,v,r,s,[x for x in perms if tuple(r[j] for j in x)==s]))
 return comp,hits
for label,ws in [('all',W),('unsolved',[w for w in W if w[0]<56]),('cluster',[w for w in W if 29<=w[0]<=33])]:
 c,h=audit(ws);print(label,'3-rune words',len(ws),'comparisons',c,'hits',len(h),'unique words',len(set(tuple(sorted(x[5])) for x in h)))
 if label=='all':
  for p,k,q,l,v,r,s,pp in sorted(h):print(f'p{p}:{k} -> p{q}:{l} sum {v} {tuple(G[list(r)])}->{tuple(G[list(s)])} perms',pp)
  print('permutation counts (ambiguous counted separately)',collections.Counter(tuple(x[7]) for x in h));print('distance counts',collections.Counter(x[2]-x[0] for x in h))
# empirical null: shuffle letters within three-rune word pool on each page, retaining page frequencies and number of words. Also reject doublets? preserve within-word doublet count via row shuffle conditioned? use alternate null with independently sampled triples conditional on no adjacent doublet for non-doublet slots, exact fixed page counts not retained.
# Efficient count using sorted codes and sum counts; prime and multiset counts by page, difference total minus within-page.
X=np.array([r for p,k,r,v in W]); pages=np.array([p for p,k,r,v in W]); pagegroups=[np.where(pages==p)[0] for p in np.unique(pages)]; primeflag=np.array([isprime(i) for i in range(328)])
def count(X):
 vals=G[X].sum(1); mask=primeflag[vals]; ss=np.sort(X,axis=1); key=ss[:,0]*841+ss[:,1]*29+ss[:,2];
 def pairs(a):
  _,n=np.unique(a,return_counts=True);return int(np.sum(n*(n-1)//2))
 return pairs(vals[mask])-pairs((vals+328*pages)[mask]),pairs(key[mask])-pairs((key+24389*pages)[mask])
obs=count(X); print('observed count',obs)
rng=np.random.default_rng(88828);R=10000; out=np.empty((R,2),int)
for i in range(R):
 Y=X.copy()
 for g in pagegroups:Y[g]=rng.permutation(X[g].ravel()).reshape(-1,3)
 out[i]=count(Y)
print('pagewise shuffle mean',out.mean(0),'p hits >=obs',(1+sum(out[:,1]>=obs[1]))/(R+1),'ratio obs',obs[1]/obs[0],'null ratio mean',np.mean(out[:,1]/out[:,0]),'ratio p >=obs',(1+sum(out[:,1]/out[:,0]>=obs[1]/obs[0]))/(R+1),'null comparables range',np.quantile(out[:,0],[.025,.975]))
# fixed unordered triples, randomize order, preserve admissible distinct permutations with no adjacent equality wherever observed no equality. Compare count exact vs nonexact, swap classes, orientation.
_,h=audit(W); ids={ (p,k):i for i,(p,k,r,v) in enumerate(W)}; edges=np.array([(ids[p,k],ids[q,l]) for p,k,q,l,v,r,s,pp in h]); u,v=edges.T
# conditional null on unordered words, keep repeated-adjacent status.
options=[]
for r in X:
 opts=set(itertools.permutations(r)); adj=(r[0]==r[1])+(r[1]==r[2]) # numpy bool add yields OR, fine
 opts=[o for o in opts if ((o[0]==o[1]) or (o[1]==o[2]))==bool(adj)];options.append(np.array(sorted(opts)))
# only edge vertices
Y=np.tile(X,(R,1,1)) if False else None
verts=np.unique(edges); draws={j:options[j][rng.integers(len(options[j]),size=R)] for j in verts}; eq=np.zeros(R,int); reversal=np.zeros(R,int);swap23=np.zeros(R,int)
for i,j in edges:
 a,b=draws[i],draws[j];eq+=(a==b).all(1);reversal+=(a[:,::-1]==b).all(1);swap23+=(a[:,[0,2,1]]==b).all(1)
obs2=np.array([(X[u]==X[v]).all(1).sum(),(X[u,::-1]==X[v]).all(1).sum(),(X[u][:,[0,2,1]]==X[v]).all(1).sum()]); print('exact/reversal/swap23 observed',obs2,'conditional means',[x.mean() for x in [eq,reversal,swap23]],'p upper',[(1+sum(x>=o))/(R+1) for x,o in zip([eq,reversal,swap23],obs2)])
# Look for four-page classes and parallelogram page indices, conditional on prime-sum page counts.
classes=collections.defaultdict(list)
for i,(p,k,r,v) in enumerate(W):
 if isprime(v):classes[tuple(sorted(r))].append(i)
large=[(k,np.array(v)) for k,v in classes.items() if len(v)>=4]
print('unordered classes with >=4 occurrences',[(tuple(G[list(k)]),[(W[i][0],W[i][1]) for i in ids]) for k,ids in large])
def rectangle(p):
 return len(set(p))==4 and p[0]+p[3]==p[1]+p[2]
obs_rect=sum(rectangle(sorted(pages[list(c)])) for k,ids in large for c in itertools.combinations(ids,4));print('observed four-page additive rectangles',obs_rect)
# draw pages without replacement from matching prime-sum pools for each large class; jointly permute within sum, keeping occurrence identities.
sums=G[X].sum(1); sumgroups={v:np.where(sums==v)[0] for v in {int(G[list(k)].sum()) for k,ids in large}}
null=np.zeros(R,int)
for v,g in sumgroups.items():
 shuffled=pages[g][rng.random((R,len(g))).argsort(axis=1)]; loc={i:j for j,i in enumerate(g)}
 for k,ids in large:
  if int(G[list(k)].sum())!=v:continue
  for c in itertools.combinations(ids,4):
   a=np.sort(shuffled[:,[loc[i] for i in c]],axis=1);null+=((np.diff(a,axis=1)>0).all(1)&(a[:,0]+a[:,3]==a[:,1]+a[:,2]))
print('four-page additive rectangle conditional null mean',null.mean(),'p>=obs',(1+sum(null>=obs_rect))/(R+1))
