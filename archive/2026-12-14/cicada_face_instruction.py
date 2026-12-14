from pathlib import Path
import numpy as np,json,itertools
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()}
k=ix('ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ');dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-k[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(k)])%29}
sel=[1,8,12,14,15]; C=x.reshape(27,27)
params=np.array(list(itertools.product(range(1,29),range(29))));maps=(params[:,0,None]*np.arange(29)+params[:,1,None])%29;mid=29*np.arange(29)+maps
sources=[]; names=[]
for mode,d in [('raw',raw),('decoded',dec)]:
 y=np.concatenate([d[i] for i in sel]).reshape(26,26)
 for flip,rot in itertools.product(range(2),range(4)):
  z=np.rot90(y.T if flip else y,rot)
  for rep,z2 in [('index',z),('GPmod29',P[z]%29)]:
   sources.append(z2);names.append((mode,flip,rot,rep))
S=np.array(sources); train=np.zeros((26,26),bool);train[:12]=1;test=np.zeros_like(train);test[14:]=1
mixed=np.array([1,-1,-1,1]);stencils=np.array([v for v in itertools.product([-1,0,1],repeat=4) if any(v) and next(t for t in v if t)!=-1]); assert len(stencils)==40
def corners(g):return np.array([g[:-1,:-1],g[:-1,1:],g[1:,:-1],g[1:,1:]])
def targets(g,st):return np.einsum('ik,krc->irc',st,corners(g))%29
def scan(g,st,mask=train,hold=test):
 T=targets(g,st); best=None; nties=0
 for i,t in enumerate(T):
  for j,s in enumerate(S):
   a=np.bincount(29*s[mask]+t[mask],minlength=841);scores=a[mid].sum(1);v=int(scores.max());h=int(scores.argmax());te=int(np.sum(maps[h,s[hold]]==t[hold]));
   if best is None or v>best[0]:best=(v,i,j,h,te);nties=int(sum(scores==v))
   elif v==best[0]:nties+=int(sum(scores==v))
 return best,nties
for st in [mixed[None],stencils]:
 b,t=scan(C,st);v,i,j,h,te=b;print('stencil family',len(st),'candidate configurations',len(st)*len(S)*len(params),'train',v,'of',train.sum(),'test',te,'of',test.sum(),'stencil',st[i].tolist(),'source',names[j],'affine',params[h].tolist(),'ties',t,flush=True)
 if len(st)==1: primary=b
T=targets(C,mixed[None])[0];print('fixed mixed diff direct matches',[(names[j],int(sum((s==T).ravel()))) for j,s in enumerate(S) if names[j][1:3]==(0,0)])
def integrate(t):
 g=C.copy();g[1:,1:]=0
 for r in range(26):
  for c in range(26):g[r+1,c+1]=(t[r,c]+g[r+1,c]+g[r,c+1]-g[r,c])%29
 return g
assert np.array_equal(integrate(T),C)
print('true faces plus 53 boundary entries reconstruct',np.sum(integrate(T)==C),'of 729')
synthetic=integrate((7*S[0]+11)%29);b,t=scan(synthetic,mixed[None]);print('positive control',b[0],b[4], 'source',names[b[2]], 'affine',params[b[3]].tolist(),flush=True)
rng=np.random.default_rng(3301); null=[]; bounds=np.cumsum([0]+[len(ix(t)) for t in pages]);
for _ in range(250):
 y=x.copy()
 for lo,hi in zip(bounds[:-1],bounds[1:]):
  a=np.arange(lo,hi);a=a[y[a]!=0];y[a]=rng.permutation(y[a])
 b,_=scan(y.reshape(27,27),mixed[None]);null.append([b[0],b[4]])
n=np.array(null);print('250 conditional controls train/test mean',n.mean(0).tolist(),'p training',float((1+sum(n[:,0]>=primary[0]))/251),'p heldout',float((1+sum(n[:,1]>=primary[4]))/251),flush=True)
cuts={0,729};n=0
for ch in ''.join(pages):
 if ch in A:n+=1
 elif ch in '-.':cuts.add(n)
cuts=sorted(cuts); words=[(a,b) for a,b in zip(cuts[:-1],cuts[1:]) if b-a==7];known=np.ones(729,bool)
for a,b in words:known[a:b]=0
known=known.reshape(27,27);valid=corners(known).all(0);b,_=scan(C,mixed[None],valid,np.zeros_like(valid));print('masked word fit',b[0],'of',valid.sum(),'source',names[b[2]],'affine',params[b[3]].tolist());pred=maps[b[3],S[b[2]]];G=np.where(known,C,-1); niter=0
while True:
 votes={}
 for r,c in np.ndindex(26,26):
  pts=[(r,c),(r,c+1),(r+1,c),(r+1,c+1)];vv=np.array([G[p] for p in pts]);h=np.flatnonzero(vv==-1)
  if len(h)!=1:continue
  i=h[0];vv[i]=0;v=int((pred[r,c]-mixed@vv)*mixed[i]%29);votes.setdefault(pts[i],[]).append(v)
 updates={p:v[0] for p,v in votes.items() if len(set(v))==1}
 if not updates:break
 for p,v in updates.items():G[p]=v
 niter+=1
print('hidden words',len(words),'hidden runes',int((~known).sum()),'predictions',int(((G!=-1)&~known).sum()),'correct',int(((G==C)&~known).sum()),'iterations',niter)
for a,b in [(376,383),(533,540)]: print('target',a+1,b,'predicted',G.ravel()[a:b].tolist(),'actual',x[a:b].tolist())
y=np.concatenate([dec[i] for i in sel]).reshape(26,26);alphabet=np.unique(y);idx=np.full(29,-1);idx[alphabet]=np.arange(26);u,v,w=x[:-2],x[1:-1],x[2:];eligible=(idx[u]>=0)&(idx[v]>=0);tr=eligible&(np.arange(len(w))<360);te=eligible&(np.arange(len(w))>=362);best=None
for fl,ro in itertools.product(range(2),range(4)):
 z=np.rot90(y.T if fl else y,ro);a=z[idx[u],idx[v]];ct=np.bincount(29*a[tr]+w[tr],minlength=841);scores=ct[mid].sum(1);h=scores.argmax();b=(int(scores[h]),int(sum(maps[h,a[te]]==w[te])),fl,ro,h,int(sum(a[te]==w[te])))
 if best is None or b[0]>best[0]:best=b
print('pair-index lookup test',best,'train/test denominators',tr.sum(),te.sum(),'affine',params[best[4]].tolist())
