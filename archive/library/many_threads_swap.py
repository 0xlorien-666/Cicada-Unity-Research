from pathlib import Path
exec(Path(__file__).with_name('digraph_path_audit.py').read_text().split('obs=stats(G)')[0])
rng=np.random.default_rng(6029)
E=idx['E'];O=idx['O']; x=np.eye(29,dtype=int); target=x[E]-x[O]
def score(g):
 f=g.reshape(6,273).T; h=x[f].sum(1); l=h[:136];r=h[:136:-1];diff=l-r; eo=np.all(diff==target,1)|np.all(diff==-target,1); ov=np.minimum(l,r).sum(1); n=(src[f]>=0).sum(1);q=(n>=2)&(op[f].sum(1)==0)&~(V[f].sum(1)==0).all(1); both=q[:136]&q[:136:-1];return np.array([(ov>=5).sum(),eo.sum(),(eo&both).sum()])
obs=score(G); print('any mirrored multiset overlap >=5, E/O only swap, E/O swap both nontrivial zero',obs.tolist());
for mode in ['whole','circular','row']:
 vals=[]
 for _ in range(4999):
  g=G.copy().reshape(6,273)
  for r in g:
   if mode=='whole':
    ii=r!=0;r[ii]=rng.permutation(r[ii])
   elif mode=='circular':r[:]=np.roll(r,rng.integers(273))
   else:r[:]=r.reshape(7,39)[rng.permutation(7)].ravel()
  vals.append(score(g))
 vals=np.array(vals);print(mode,'means',vals.mean(0).tolist(),'hits',np.sum(vals>=obs,0).tolist())
for j in [46,226,133]:print(j+1,[(p,latin[v],int(gp[v])) for p,v in zip(ids,G.reshape(6,273)[:,j])])
