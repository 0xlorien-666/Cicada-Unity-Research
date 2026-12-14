from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
from itertools import permutations
from scipy.spatial.distance import cdist
rng=np.random.default_rng(20261210)
# Image symbol 3: equal-arm orthogonal cross, center and 4 endpoints. Compare measured p7 dots with optimally translated/rotated/scaled cross (all labelings).
dots=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])
z=(dots[:,0]+1j*dots[:,1]);z-=z.mean();cross=np.array([0,1,1j,-1,-1j]);best=(1e9,None)
for p in permutations(range(5)):
 c=cross[list(p)];a=np.vdot(c,z)/np.vdot(c,c);err=np.linalg.norm(z-a*c)/np.linalg.norm(z)
 if err<best[0]:best=(err,p)
print('dot cross normalized RMS',best)
# Actual page 55, three squares; use geometric D4 orbits, no tuned mask.
x=H[232:];x=x[x!=20];q=x.reshape(3,5,5);r,c=np.indices((5,5));a=np.abs(r-2);b=np.abs(c-2);lab=np.sort(np.stack([a,b]),axis=0);keys=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)];masks=np.array([(lab[0]==i)&(lab[1]==j) for i,j in keys]);print('D4 orbit keys',keys)
for k,m in zip(keys,masks):print(k,'size',m.sum(),'GP',gp[q[:,m]].sum(1).tolist(),'index',q[:,m].sum(1).tolist())
# 5-point cross, inner 4 arms plus center, then full axial cross. Compare totals to pre-existing anchors in the two representations; controls hold each square inventory and F positions.
M=np.array([masks[0]|masks[1],masks[0]|masks[1]|masks[2],masks[0]|masks[3],masks[0]|masks[3]|masks[5]])
labels=['inner plus','full plus','inner diagonal X','full diagonal X'];targets=np.array([29,41,55,56,79,91,109,126,137,174,216,232,253,261,268,273,279,290,308,421,464,620,761,809,919,1033,1096,1229,1729,3301]);
# combined mask statistics, also individual layers
z=np.tile(q.reshape(1,3,25),(20001,1,1));
for j in range(3):
 g=np.flatnonzero(z[0,j]!=0);z[1:,j,g]=rng.permuted(z[1:,j,g],axis=1)
for name,m in zip(labels,M):
 v=z[:,:,m.ravel()];s=gp[v].sum(-1);t=v.sum(-1); print('cross',name,'GP',s[0].tolist(),int(s[0].sum()),'index',t[0].tolist(),int(t[0].sum()))
# test reflect & quarter-turn matches inside each 5x5 square (exclude fixed cells and F), across all three layers.
grid=np.arange(25).reshape(5,5); ops=[grid[:,::-1],grid[::-1],grid.T,np.rot90(grid.T,2),np.rot90(grid),np.rot90(grid,2)];res=[]
for op in ops:
 j=op.ravel();i=np.flatnonzero(j!=np.arange(25));k=j[i];res.append(((z[:,:,i]==z[:,:,k])&(z[:,:,i]!=0)).sum((1,2)))
res=np.array(res).T;print('D4 exact matches identity per transform',res[0].tolist(),'null means',res[1:].mean(0).round(2).tolist());mu=res[1:5001].mean(0);sd=res[1:5001].std(0);w=(res-mu)/sd;print('D4 adjusted tail',int((w[5001:].max(1)>=w[0].max()).sum()),15000)
# Phase validation: previous t3 fixed; compare four quadrants/half reflection pairs and split halves across rows, controls page/ring conditioned.
ids=G[3:-3,3:-3]; xx=H[ids.ravel()];Z=np.tile(xx,(20001,1));
for pg in [ids.ravel()<232,ids.ravel()>=232]:
 for ring in rings[3:]:
  jj=np.flatnonzero(pg & np.isin(ids.ravel(),ring)&(xx!=0));Z[1:,jj]=rng.permuted(Z[1:,jj],axis=1)
lg=np.log(gp[Z]); t=25.01085758014569; delta=lg[:,64:]-lg[:,:64]; v=np.exp(1j*t*delta)
for name,j in [('all',np.arange(64)),('left',np.flatnonzero(np.arange(64)%16<8)),('right',np.flatnonzero(np.arange(64)%16>=8)),('first 32',np.arange(32)),('last 32',np.arange(32,64))]:
 w=np.abs(v[:,j].mean(1));print('phase',name,'observed',w[0],'null mean',w[1:].mean(),'tail',int((w[1:]>=w[0]).sum()),20000,'angle',np.angle(v[0,j].mean()))
# independent geometry: compare phase for equally spaced half turns / reflections on the 8x16 rectangle
base=np.arange(128).reshape(8,16);pairs=[(base[:4].ravel(),base[4:].ravel()),(base[:,:8].ravel(),base[:,8:].ravel()),(base[:4].ravel(),base[4:][::-1].ravel()),(base[:,:8].ravel(),base[:,8:][:,::-1].ravel()),(base[:4].ravel(),base[4:][::-1,::-1].ravel())]
for name,(i,j) in zip(['vertical translate','horizontal translate','top-bottom mirror','left-right mirror','half turn'],pairs):
 w=np.abs(np.exp(1j*t*(lg[:,j]-lg[:,i])).mean(1));print('phase geometry',name,w[0],w[1:].mean(),int((w[1:]>=w[0]).sum()),20000)
# Local frequency shape, independent fixed grid around integer 25 vs actual zeta zero. Show near-continuous frequency effects.
freq=[23,24,24.5,25,t,25.5,26,27,30.424876125859512];
for f in freq:
 w=np.abs(np.exp(1j*f*delta).mean(1));print('phase frequency',f,w[0],int((w[1:]>=w[0]).sum()),20000)
# fixed t3 and earlier lag64 on all other sections: contiguous 128 runes, 8x16, page start windows; not matched null, just descriptive.
for s in range(7,16):
 y=seq(text(s)); vals=[]
 for j in range(0,len(y)-127,128):
  u=np.log(gp[y[j:j+128]]);vals.append(abs(np.exp(1j*t*(u[64:]-u[:64])).mean()))
 print('section nonoverlap phase',s,len(vals),max(vals) if vals else None)
# Compare full + and X, disjoint except centers. Keep previous inner/outer/center inventories fixed per square.
B=200000; counts=np.zeros(5,int); ex=np.zeros(2,int);outer=(np.maximum(a,b)==2).ravel();inner=(np.maximum(a,b)==1).ravel();plus=M[1].ravel();diag=M[3].ravel(); print('difference full diagonal minus plus', int(gp[q[:,M[3]]].sum()-gp[q[:,M[1]]].sum()),int(q[:,M[3]].sum()-q[:,M[1]].sum()))
for _ in range(B//10000):
 w=np.tile(q.reshape(1,3,25),(10000,1,1))
 for j in range(3):
  for m in [outer,inner]:
   g=np.flatnonzero(m&(w[0,j]!=0));w[:,j,g]=rng.permuted(w[:,j,g],axis=1)
 d=gp[w[:,:,diag]].sum((1,2))-gp[w[:,:,plus]].sum((1,2)); e=w[:,:,diag].sum((1,2))-w[:,:,plus].sum((1,2));counts += [(d==1).sum(),(e==1).sum(),((d==1)&(e==1)).sum(),((abs(d)<=1)&(abs(e)<=1)).sum(),((abs(d)==1)&(abs(e)==1)).sum()]
print('cross null preserving rings: GP diff+1, index diff+1, both+1, both within1, both abs1',counts.tolist(),B)
# Cross/diagonal balancing also happens in the documented magic square. Compare arithmetic directly.
magic=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
print('magic full plus, X',magic[M[1]].sum(),magic[M[3]].sum())
