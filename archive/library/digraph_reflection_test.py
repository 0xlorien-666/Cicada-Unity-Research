from pathlib import Path
exec(Path(__file__).with_name('digraph_path_audit.py').read_text().split('obs=stats(G)')[0])
def mirror(g):
 f=g.reshape(6,273).T;n=(src[f]>=0).sum(1);b=(V[f].sum(1)==0).all(1);q=(n>=2)&(op[f].sum(1)==0)&~b;h=np.stack([(f==i).sum(1) for i in multi],1); m=q[:136]&q[:136:-1];same=(h[:136]==h[:136:-1]).all(1);return np.array([q.sum(),m.sum(),(m&same).sum()])
obs=mirror(G);rng=np.random.default_rng(217);print('obs scalar-only, reflected pairs, same multiset',obs)
for mode in ['whole','circular','row']:
 v=[]
 for _ in range(4999):
  g=G.copy().reshape(6,273)
  for r in g:
   if mode=='whole':
    k=np.flatnonzero(r!=0);r[k]=rng.permutation(r[k])
   elif mode=='circular':r[:]=np.roll(r,rng.integers(273))
   else:r[:]=r.reshape(7,39)[rng.permutation(7)].ravel()
  v.append(mirror(g))
 v=np.array(v);print(mode,v.mean(0),np.sum(v>=obs,0),'conditional exactly3',sum(v[:,0]==3),sum((v[:,0]==3)&(v[:,2]>=1)))
