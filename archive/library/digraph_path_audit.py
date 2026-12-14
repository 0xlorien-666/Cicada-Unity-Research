from pathlib import Path
import ast,itertools
import numpy as np
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
core=ast.parse(z.read('cicada_tools-main/core.py').decode());cls=next(n for n in core.body if isinstance(n,ast.ClassDef) and n.name=='RuneUtils');latin=ast.literal_eval(next(n.value for n in cls.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='_LATIN' for t in n.targets)))
idx={v:i for i,v in enumerate(latin) if len(v)==1}; multi=np.array([i for i,v in enumerate(latin) if len(v)==2]); src=np.full(29,-1);dst=src.copy(); op=np.zeros(29,int);V=np.zeros((29,8),int); nodes=sorted(set(''.join(latin[i] for i in multi)))
for i in multi:
 x,y=map(idx.get,latin[i]);src[i]=x;dst[i]=y;op[i]=(gp[x]-gp[y])//6;V[i,nodes.index(latin[i][0])]+=1;V[i,nodes.index(latin[i][1])]-=1
print('ops',[(latin[i],int(op[i])) for i in multi])
def chain(r):
 q=r[src[r]>=0];a,b=q[:-1],q[1:]; c=dst[a]==src[b];return np.array([c.sum(),(c&(src[a]==dst[b])).sum(),max(0,len(q)-1),(c[:-1]&c[1:]).sum()])
print('section chain stats compatible,inverse,total,triples')
for i in range(18):print(i,chain(raw(i)).tolist(), ('decoded '+str(chain(decode(i)).tolist())) if i in solved else '')
P={p['number']:r for i in range(7,16) for p,t,r in page_arrays(i)}; ids=[11,17,21,25,41,44]; G=np.stack([P[p] for p in ids]).reshape(6,7,3,13); w=np.array([-1,1,-1,1,-1,1]);
def fibers(g,axis):return np.moveaxis(g,axis,-1).reshape(-1,g.shape[axis])
def stats(g):
 out=[]
 for ax in range(4):
  f=fibers(g,ax); n=(src[f]>=0).sum(1); sums=op[f].sum(1); vv=V[f].sum(1); mask=n>=2; zz=(sums==0)&mask; bal=(vv==0).all(1)&mask
  # count compatible pairs of consecutive operators, including gaps
  c=0; inv=0
  for gap in range(1,f.shape[1]):
   l=f[:,:-gap];r=f[:,gap:]; m=(src[l]>=0)&(src[r]>=0)
   for k in range(1,gap):m&=src[f[:,k:k+l.shape[1]]]<0
   m&=dst[l]==src[r];c+=m.sum();inv+=(m&(src[l]==dst[r])).sum()
  out.extend([zz.sum(),bal.sum(),(zz&~bal).sum(),c,inv])
 n=(src[g]>=0).sum(0); s=np.einsum('p,prbc->rbc',w,op[g]); vv=np.einsum('p,prbck->rbck',w,V[g]); mask=n>=2; zz=(s==0)&mask; bal=(vv==0).all(-1)&mask
 out.extend([zz.sum(),bal.sum(),(zz&~bal).sum()]);return np.array(out)
obs=stats(G); print('axis stats rows page,row,branch,col: zero,balanced,scalar-only,compatible,inverse');print(obs[:20].reshape(4,5));print('alternating',obs[20:]);
rng=np.random.default_rng(1210); B=999;res=[]
for k in range(B):
 g=G.copy().reshape(6,273)
 for r in g:
  j=np.flatnonzero(r!=0);r[j]=rng.permutation(r[j])
 res.append(stats(g.reshape(G.shape)))
res=np.array(res);print('null means',res.mean(0));print('null >=',np.sum(res>=obs,axis=0));print('null <=',np.sum(res<=obs,axis=0));
for ax in range(4):
 f=fibers(G,ax); n=(src[f]>=0).sum(1); sums=op[f].sum(1); vv=V[f].sum(1); j=np.flatnonzero((n>=2)&(sums==0)&~(vv==0).all(1));print('non-graph scalar cancellation axis',ax,[(int(k),[latin[i] for i in f[k] if src[i]>=0]) for k in j])
for k in [2,3,4]:print('zero multiset length',k,[(tuple(latin[i] for i in q),bool(np.all(V[list(q)].sum(0)==0))) for q in itertools.combinations_with_replacement(multi,k) if op[list(q)].sum()==0])
