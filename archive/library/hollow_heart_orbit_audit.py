import numpy as np, zipfile,json
from pathlib import Path
from collections import Counter
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(s):return np.array([A.index(c) for c in s if c in A],int)
h=np.concatenate([seq(p['text']) for p in D[15]['pages']]); G=np.arange(308).reshape(14,22); a=G[3:7,3:-3];b=a+88; X=h[a];Y=h[b];anchors=Y==14*X%29
T=np.array([[1,1],[-1,1]]); P=[np.eye(2,dtype=int)]
for i in range(1,29):P.append(P[-1]@T%29)
assert np.array_equal(P[-1],P[0]);print('T^4',P[4].tolist())
label=np.full((29,29),-1); sizes=[]
for i in range(29):
 for j in range(29):
  if label[i,j]>=0:continue
  v=np.array([i,j]);q=v.copy();n=0
  while True:
   label[tuple(q)]=len(sizes);n+=1;q=T@q%29
   if np.array_equal(v,q):break
  sizes.append(n)
print('orbit histogram',dict(Counter(sizes)))
# Slope relation between the two halves, a single 2D vector per pair.
# Orbit of 14 (previously selected) is 14,26,2,10; do not count existing anchors as predictions.
slopes=[14,26,2,10];new=~anchors
print('anchor count',anchors.sum(),'slope counts',[(m,int((Y==m*X%29).sum()),int(((Y==m*X%29)&new).sum())) for m in slopes]);
# Test orbit as a prediction on the 51 unexplained positions; keep original 13 fixed and shuffle other lower half values, preserving inventory.
rng=np.random.default_rng(1210);B=100000; Z=np.tile(Y.ravel(),(B,1)); m=new.ravel(); Z[:,m]=rng.permuted(Z[:,m],axis=1);x=X.ravel();
# condition controls on no additional x14 matches (same 13 anchors); rare ~15%.
ok=~np.any((Z[:,m]==14*x[m]%29),axis=1);Z=Z[ok];
q=(np.any(Y[...,None]==X[...,None]*np.array(slopes[1:])%29,axis=-1)&new).sum(); null=np.any(Z[:,m,None]==x[None,m,None]*np.array(slopes[1:])%29,axis=-1).sum(1)
print('new slope orbit',q,'of',m.sum(),'conditional null',sum(null>=q),len(null),'mean',null.mean())
# Pair neighbors in horizontal blocks: test whether corresponding vectors share a T orbit.
# Use two disjoint sets of 2D vectors, with both coordinates not previously matched.
for name,xx,yy,mask in [('horizontal',X.reshape(-1,2),Y.reshape(-1,2),new.reshape(-1,2).all(1)),('vertical',X.T.reshape(-1,2),Y.T.reshape(-1,2),new.T.reshape(-1,2).all(1))]:
 v=xx[mask];w=yy[mask];same=label[v[:,0],v[:,1]]==label[w[:,0],w[:,1]];pred=np.einsum('kij,nj->kni',P[:28],v)%29;hits=(pred==w).all(2).sum(1);print(name,'unused blocks',len(v),'orbit hits',same.sum(),'fixed powers',hits.tolist());
 # shuffle whole lower vectors (preserve within-vector structure).
 WW=rng.permuted(np.tile(w,(B,1,1)),axis=1);nl=(label[v[:,0],v[:,1]][None,:]==label[WW[:,:,0],WW[:,:,1]]).sum(1);print(name,'block-shuffle tail',sum(nl>=same.sum()),B,'mean',nl.mean())
# Jordan fourth-power classes: equality iff ratio in fourth roots of unity (nonzero), test new matches for actual corresponding symbols using rune index or GP residues.
for nm,vals in [('index',np.arange(29)),('GP',np.array(list(primerange(2,110)))%29)]:
 u=vals[X.ravel()[m]];v=vals[Y.ravel()[m]];w=vals[Z[:,m]];obs=(u**4%29==v**4%29).sum();ns=(u[None,:]**4%29==w**4%29).sum(1);print('J4 equality',nm,obs,len(u),'tail',sum(ns>=obs),len(ns),'mean',ns.mean())
