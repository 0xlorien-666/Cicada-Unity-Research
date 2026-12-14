from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import hypergeom
import ast
core=ast.parse(z.read('cicada_tools-main/core.py').decode()); cls=next(n for n in core.body if isinstance(n,ast.ClassDef) and n.name=='RuneUtils'); latin=ast.literal_eval(next(n.value for n in cls.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='_LATIN' for t in n.targets)))
print('alphabet',list(zip(latin,gp)))
# Tree names based on the Old English rune poem; narrow and broad masks fixed before testing.
sets={'trees':[12,17,24,25], 'plants':[2,12,14,17,24,25]}
P={i:raw(i) for i in range(7,16)}; treegroups=[9,12,14]; other=[i for i in P if i not in treegroups]; rng=np.random.default_rng(739)
for name,ix in sets.items():
 m=np.isin(np.arange(29),ix); x=np.array([np.bincount(P[i],minlength=29) for i in P]); count=x[:,m].sum(1); n=x.sum(1); print(name,'sum',gp[ix].sum(),'by section',list(zip(P,count.tolist(),n.tolist())))
 u=sum(count[i-7] for i in treegroups); v=sum(count[i-7] for i in other); a1=sum(n[i-7] for i in treegroups); b=sum(n[i-7] for i in other); print('tree/other',u,a1,v,b,'one-sided hypergeom',hypergeom.sf(u-1,a1+b,u+v,a1))
 # Compare tree semantic subset against random equally sized rune subsets, holding art groups fixed.
 h=x[[i-7 for i in treegroups]].sum(0)/a1-x[[i-7 for i in other]].sum(0)/b
 obs=h[ix].sum(); vals=np.array([h[rng.choice(29,len(ix),replace=False)].sum() for _ in range(9999)]); print('mask contrast',obs,'random >=',sum(vals>=obs),'/9999','abs >=',sum(abs(vals)>=abs(obs)))
# F interruptions as words rather than cipher markers: inspect solved local tokens without reproducing passages.
for i in [1,5,16]:
 r=raw(i); f=np.flatnonzero(r==0); skip=d[i][1]['transformers'][0]['interrupt_indices']; plain=decode(i); words=[]; off=0
 for p,t,q in page_arrays(i,True):
  for w in re.findall('['+a+']+',t):
   if len(w): words.append((off,off+len(w),w));off+=len(w)
 print('F control',i,'known skip',len(skip),'cipher F',len(f),'skip word lengths',[(j+1,next((e-s for s,e,w in words if s<=j<e),None),next((j-s+1 for s,e,w in words if s<=j<e),None)) for j in skip]);print('skip standalone',sum(any(s==j and e==j+1 for s,e,w in words) for j in skip))
# Broaden the prior reflected swap test to any digraph matching the two differing symbols,
# without choosing EO specifically or requiring operator cancellation.
pg={p['number']:r for i in range(7,16) for p,t,r in page_arrays(i)}; ids=[11,17,21,25,41,44]; G=np.stack([pg[p] for p in ids]); eye=np.eye(29,dtype=int); idx={v:i for i,v in enumerate(latin) if len(v)==1}; triples=[(idx[v[0]],idx[v[1]],i) for i,v in enumerate(latin) if len(v)==2];
def score(g):
 h=eye[g.T].sum(1); l=h[:136];r=h[:136:-1]; delta=l-r; ov=np.minimum(l,r).sum(1); match=np.zeros(136,bool)
 for u,v,k in triples:
  q=eye[u]-eye[v];match |= ((delta==q).all(1)|(delta==-q).all(1))&(l[:,k]>0)&(r[:,k]>0)
 return np.array([(ov==5).sum(),match.sum()]), np.flatnonzero(match)+1
obs,loc=score(G);print('reflection generic',obs,loc)
for mode in ['whole','circular','row']:
 vals=[]
 for _ in range(4999):
  g=G.copy()
  for r in g:
   if mode=='whole': ix=r!=0;r[ix]=rng.permutation(r[ix])
   elif mode=='circular':r[:]=np.roll(r,rng.integers(273))
   else:r[:]=r.reshape(7,39)[rng.permutation(7)].ravel()
  vals.append(score(g)[0])
 vals=np.array(vals); print(mode,'means',vals.mean(0),'hits',np.sum(vals>=obs,0))
