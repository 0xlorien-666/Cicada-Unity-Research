import numpy as np,zipfile,json,re
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9))); R=[]; marks={k:[] for k in ['word','clause','line','page']}; lengths=[]
for p in d['pages']:
 marks['page'].append(len(R)); start=len(R)
 for c in p['text']:
  if c in A:R.append(A.index(c))
  elif c in '-.\n':
   if c=='-':marks['word'].append(len(R))
   if c=='.':marks['clause'].append(len(R))
   if c=='\n':marks['line'].append(len(R))
 lengths.append(len(R)-start)
R=np.array(R); N=len(R); pos=np.arange(N); D=(809*(pos-1)+1)%N; m=(D!=pos); marks['F']=np.flatnonzero(R==0); page=np.repeat(np.arange(8,15),lengths); rng=np.random.default_rng(91729); groups=[np.flatnonzero(page==p) for p in range(8,15)]
print('actual raw heading',d['pages'][0]['text'][:100]); print('lengths',lengths);print('heading sequence',R[:12]);
# Test marker alignments fixed transformation, randomize per page independently (count-preserving)
for name,inds in marks.items():
 ids=np.unique(np.array(inds,dtype=int)); ids=ids[ids<N]; v=np.isin(pos,ids); o=sum(v&v[D]&m); null=[]; B=10000
 for _ in range(B//100):
  x=np.tile(v,(100,1))
  for g in groups:x[:,g]=rng.permuted(x[:,g],axis=1)
  null.extend((x&x[:,D]&m).sum(1))
 null=np.array(null);print('marker',name,'count',sum(v),'matches',o,'null mean',null.mean(),'tails high/low',sum(null>=o),sum(null<=o))
# count matches after replacing the three highest contributing labels, and inspect per-page pairs.
q=(R==R[D])&(R!=0)&m; print('matching rune counts',Counter(R[q])); top=[7,9,14]; valid=(~np.isin(R,top))&(R!=0); o=sum(q&valid); print('without top labels',o); print('pages 8&11 matched incident',sum(q&((page==8)|(page[D]==8)|(page==11)|(page[D]==11))))
# local match positions, nearest neighbor repeated correspondence for affine address n+1, T(n)+809. Null fixed page inventories F.
def stats(x):
 y=(x==x[:,D])&(x!=0)&m; return np.stack([ (y&~np.isin(x,top)).sum(1),(y&np.roll(y,1,axis=1)).sum(1),(y&((page==8)|(page[D]==8)|(page==11)|(page[D]==11))).sum(1),(y&~((page==8)|(page[D]==8)|(page==11)|(page[D]==11))).sum(1)],1)
o=stats(R[None])[0];null=[]
for _ in range(100):
 x=np.tile(R,(100,1))
 for g in groups:
  g=g[R[g]!=0]; x[:,g]=rng.permuted(x[:,g],axis=1)
 null.append(stats(x))
null=np.concatenate(null);print('stats without top labels, neighboring match, incident 8/11, other:',o,'mean',null.mean(0),'tails',(null>=o).sum(0))
# possible heading palindrome on matching positions: exact two-symbol and three-symbol cycle relation (address transforms rather than adjacent natural text)
T=np.stack([pos,D,D[D]],1);T=T[(T[:,0]<T[:,1])&(T[:,0]<T[:,2])];print('all triple matches (addresses, pages, index)',[(t.tolist(),page[t].tolist(),int(R[t[0]])) for t in T if R[t[0]]!=0 and len(set(R[t]))==1]);print('address orbit of heading',[(int(i),int(D[i]),int(D[D[i]]),R[[i,D[i],D[D[i]]]].tolist()) for i in range(12)])
# Origins constrained by mapping distinct page starts to each other.
starts=np.r_[0,np.cumsum(lengths)[:-1]]; print('page starts',starts.tolist());print('page start mapping',[(int(i),int(D[i])) for i in starts if D[i] in starts]);
q=(R==R[D])&(R!=0)&m
for i in np.flatnonzero(q&~np.roll(q,1)):
 n=1
 while q[(i+n)%N]:n+=1
 if n>1:print('matching run',int(i),n,R[i:i+n].tolist(),D[i:i+n].tolist())
cand=sorted({int((j-809*i)*pow(1-809,-1,N)%N) for i in starts for j in starts if i!=j}); DC=(809*(pos[None,:]-np.array(cand)[:,None])+np.array(cand)[:,None])%N; mc=DC!=pos; rng=np.random.default_rng(809); o=((R==R[DC])&(R!=0)&mc).sum(1);print('page-boundary candidates',len(cand),'top',[(cand[i],int(o[i])) for i in o.argsort()[-6:][::-1]])
null=[]
for _ in range(200):
 x=np.tile(R,(25,1))
 for g in groups:
  g=g[R[g]!=0];x[:,g]=rng.permuted(x[:,g],axis=1)
 s=((x[:,None,:]==x[:,DC])&(x[:,None,:]!=0)&mc).sum(-1);null.extend(s.max(1))
print('boundary restricted max null mean',np.mean(null),'tail',sum(np.array(null)>=o.max()),len(null))
