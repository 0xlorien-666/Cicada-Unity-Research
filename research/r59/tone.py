import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
from scipy.sparse import csr_matrix
m=np.load('r59/m.npy')
a=np.array(Image.open('r56/p57.jpg').convert('L').crop((690,1970,1750,3170)))<128
axes=[]
for axis,step in enumerate([4.16619,4.16363]):
 e=np.unique(np.where(np.diff(a,axis=axis))[axis]+1);k=np.rint((e-e[0])/step);s=e-k*step
 edges=np.rint((s.min()+s.max())/2+np.arange(int(k[-1])+1)*step).astype(int)
 axes.append((edges[1:]+edges[:-1]-1)/2)
y,x=np.meshgrid(*axes,indexing='ij')
src=255.-np.array(Image.open('r57/p26.jpg').convert('L').crop((0,1100,590,1790)),float)
tone=map_coordinates(src,[(y-300)/1.6+220,(x+4-528)/1.6+312],order=1)
rng=np.random.default_rng(57)
for s in [8,12]:
 Y,X=np.indices(m.shape);mask=(Y//s*s+s<=116)&((X//s*s+s<=98)|(X//s*s>=130))&(X//s*s+s<=230)
 ids=np.full(m.shape,-1);ids[mask]=np.arange(mask.sum())
 q=ids[mask];v=m[mask];tile=(Y//s*100+X//s)[mask];T=tone[mask]
 pairs=[]
 for j in (0,1):
  nxt=np.roll(ids,-1,axis=j)[mask];keep=(nxt>=0)&(tile==tile[nxt]);pairs.append((q[keep],nxt[keep]))
 for cuts in [[2,10,30],[1,2,4,8,16,32,64,128]]:
  code=tile*20+np.digitize(T,cuts)
  _,ii=np.unique(code,return_inverse=True);ii=ii.ravel();order=np.argsort(ii);sizes=np.bincount(ii);counts=np.bincount(ii,weights=v).astype(int)
  mobile=(counts>0)&(counts<sizes)
  print('tile',s,'cuts',cuts,'black',sum(v),'mobile black',sum(counts[mobile]))
  # expectation within each stratum conditional on black count; adjacent disjoint strata independent
  for i,j in pairs:
   u,w=ii[i],ii[j];p=(counts[u]/sizes[u])*(counts[w]-(u==w))/np.maximum(1,sizes[w]-(u==w))
   print('observed',sum(v[i]&v[j]),'expected',round(sum(p),3))
  groups=[z for z in np.split(order,np.cumsum(sizes)[:-1]) if 0<v[z].sum()<len(z)]
  grouped={}
  for z in groups:grouped.setdefault(len(z),[]).append(z)
  null=[]
  for rep in range(25):
   arr=np.tile(v,(200,1))
   for length,rows in grouped.items():
    z=np.array(rows);arr[:,z]=rng.permuted(arr[:,z],axis=2)
   null.extend(sum((arr[:,i]&arr[:,j]).sum(1) for i,j in pairs))
  obs=sum((v[i]&v[j]).sum() for i,j in pairs)
  print('combined',obs,'random mean',np.mean(null),'95% range',np.percentile(null,[2.5,97.5]),'upper tail',(1+sum(np.array(null)>=obs))/5001)
