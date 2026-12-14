from pathlib import Path
from itertools import permutations,product,combinations
from collections import Counter
import json,numpy as np
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()}
k=np.array([A.index(c) for c in 'ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ']);dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-k[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(k)])%29}
sel=[1,8,12,14,15]; G=np.arange(729).reshape(27,27); xhist=np.bincount(x,minlength=29)
params=np.array(list(product(range(1,29),range(29)))); maps=(params[:,0,None]*np.arange(29)+params[:,1,None])%29
mapids=(29*np.arange(29)+maps); small=np.where(np.isin(params[:,0],[1,28]))[0]
print('alphabet and inventory')
for label,y in [('LP2',x)]+[(mode,np.concatenate([d[k] for k in sel])) for mode,d in [('raw',raw),('decoded',dec)]]:
 h=np.bincount(y,minlength=29);print(label,'distinct',sum(h>0),'missing',np.where(h==0)[0].tolist(),'hist',h.tolist())
 if label=='LP2':continue
 deficits=np.maximum(h[None,:]-xhist[maps],0).sum(1); best=np.argmin(deficits); arbitrary=np.maximum(np.sort(h)-np.sort(xhist),0).sum(); print('minimum replacements identity',np.maximum(h-xhist,0).sum(),'affine',deficits[best],params[best].tolist(),'arbitrary bijection',arbitrary)
# heldout based on LP2 address parity, independent of candidate geometry.
# target layout: all 729 crosses and eight dihedral orientations, in natural plate order.
print('global affine scan; train even zero-based LP2 addresses; holdout odd')
for mode,data in [('raw',raw),('decoded',dec)]:
 y=np.concatenate([data[k] for k in sel]);best=None;hist=Counter()
 for r,c in product(range(27),repeat=2):
  pos=np.delete(np.delete(G,r,axis=0),c,axis=1).ravel();t=x[pos];m=pos%2==0
  for f,rot in product(range(2),range(4)):
   z=np.rot90(y.reshape(26,26).T if f else y.reshape(26,26),rot).ravel()
   a=np.bincount(29*z[m]+t[m],minlength=841);sc=a[mapids].sum(1);j=int(sc.argmax());score=int(sc[j]);hist[score]+=1
   if best is None or score>best[0]:
    best=(score,r,c,f,rot,j,int(np.sum(m)),int(np.sum(maps[j,z[~m]]==t[~m])),int(np.sum(~m)))
 print(mode,'best',best,'affine',params[best[5]].tolist(),'train ties',hist[best[0]])
# test plate-specific affine mapping, allowing every order and direction at four corners and center, all square orientations.
# Compute each plate/offset result once, then optimize ordering by summing per-plate training scores.
orders=list(permutations(sel)); bits=list(product(range(2),repeat=5))
length={k:len(raw[k]) for k in sel}; offsets={k:sorted({sum(length[j] for j in q) for n in range(5) for q in combinations([j for j in sel if j!=k],n)}) for k in sel}
print('plate-specific search: 5 crosses, 8 orientations, 120 orders, all 32 directions, per-plate shift or reversed alphabet')
for mode,data in [('raw',raw),('decoded',dec)]:
 best=None
 for r,c in [(0,0),(0,26),(26,0),(26,26),(13,13)]:
  pp=np.delete(np.delete(G,r,axis=0),c,axis=1)
  for f,rot in product(range(2),range(4)):
   pos=np.rot90(pp.T if f else pp,rot).ravel();target=x[pos];train=pos%2==0;cache={}
   for plate in sel:
    for off in offsets[plate]:
     n=length[plate];t=target[off:off+n];m=train[off:off+n]; options=[]
     for rev in range(2):
      z=data[plate][::-1] if rev else data[plate];a=np.bincount(29*z[m]+t[m],minlength=841);scores=a[mapids[small]].sum(1);j=int(small[scores.argmax()]);options.append((int(scores.max()),rev,j,int(np.sum(m)),int(np.sum(maps[j,z[~m]]==t[~m])),int(np.sum(~m))))
     cache[plate,off]=max(options,key=lambda v:v[0])
   for order in orders:
    off=0;out=[]
    for plate in order:out.append(cache[plate,off]);off+=length[plate]
    score=sum(v[0] for v in out)
    if best is None or score>best[0]:best=(score,r,c,f,rot,order,out,sum(v[3] for v in out),sum(v[4] for v in out),sum(v[5] for v in out))
 print(mode,'best',best,'maps',[(v[1],params[v[2]].tolist()) for v in best[6]])
# digit decompositions: indices mod 26 and 27, exactly which symbols collapse; also remove F then compare lengths.
for label,y in [('LP1 raw',np.concatenate([raw[k] for k in sel])),('LP1 decoded',np.concatenate([dec[k] for k in sel])),('LP2',x)]:
 print('dimension removal',label,'non-F',sum(y!=0),'non F or highest',sum((y!=0)&(y!=28)),'outside 26',sum(y>=26),'outside 27',sum(y>=27))
