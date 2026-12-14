import numpy as np, zipfile, json
from pathlib import Path
root=Path(__file__).parent
Z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
ns=sorted(n for n in Z.namelist() if n.endswith('section.json'))
P={p['number']:np.array([A.index(c) for c in p['text'] if c in A]) for n in ns[7:] for p in json.loads(Z.read(n))['pages']}
b=np.concatenate([P[i] for i in range(56)]);ids=np.repeat(np.arange(56),[len(P[i]) for i in range(56)])
c=b[:729];s=b[848:9519];assert len(c)==729 and len(s)==8671
# Cross cube uses centred row-major coordinates. Span uses CRT zero-based address coordinates.
def pairs(dims,crt=False):
 g=np.indices(dims).reshape(3,-1).T
 if crt:g=((g+np.array(dims)//2)%dims)-np.array(dims)//2; addr=np.sum((g%np.array(dims))*np.array([int(np.prod(dims))//p*pow(int(np.prod(dims))//p,-1,p) for p in dims]),axis=1)%np.prod(dims)
 else:g=g-np.array(dims)//2;addr=np.arange(len(g))
 lookup={tuple(q):int(a) for q,a in zip(g,addr)}
 out=[]
 for i in range(3):
  j,k=[a for a in range(3) if a!=i]
  a=g[(g[:,i]==0)&(g[:,j]>0)&(g[:,k]!=0)]
  # Plane pairs under 180-degree turn. Orient by first nonzero coordinate positive.
  out.append(np.array([(lookup[tuple(x)],lookup[tuple(-x)]) for x in a]))
 return out
C=pairs((9,9,9));S=pairs((13,23,29),True)
print('plane pair counts Cross',list(map(len,C)),'span',list(map(len,S)))
# Fixed relationship family, no fitting shifts. The identical/complement/negation rules are symmetric; other directions fixed by signed coordinate.
names=['identity','Atbash sum28','negation sum0','times14','times27','shift12','shift15','shift24']
def evaluate(x,ps):
 out=[]
 for p in ps:
  a=x[...,p[:,0]];z=x[...,p[:,1]]
  out.extend([np.sum(t,axis=-1) for t in [z==a,(z+a)%29==28,(z+a)%29==0,z==(14*a)%29,z==(27*a)%29,(z-a)%29==12,(z-a)%29==15,(z-a)%29==24]])
 return np.stack(out,axis=-1)
rng=np.random.default_rng(7298671); B=20000
def null(x,ip,ps):
 out=[]; pg=[np.flatnonzero(ip==i) for i in np.unique(ip)]
 for st in range(0,B,200):
  q=np.tile(x,(200,1))
  for ix in pg:q[:,ix]=x[ix[(np.arange(len(ix))[None,:]+rng.integers(0,len(ix),(200,1)))%len(ix)]]
  out.append(evaluate(q,ps))
 return np.concatenate(out)
co=evaluate(c,C); cn=null(c,ids[:729],C); so=evaluate(s,S);sn=null(s,ids[848:9519],S)
cz=(co-cn.mean(0))/cn.std(0); sz=(so-sn.mean(0))/sn.std(0); jj=int(np.argmax(cz));czn=(cn-cn.mean(0))/cn.std(0)
for i,(a,z) in enumerate(zip(co,so)):
 print(i//8,names[i%8], 'Cross',int(a),round(cn[:,i].mean(),2),round(cz[i],3),'span',int(z),round(sn[:,i].mean(),2),round(sz[i],3))
print('Cross best',jj//8,names[jj%8], 'count',co[jj], 'family p',(1+sum(czn.max(1)>=cz[jj]))/(B+1))
print('Fixed transfer to span',so[jj], 'expected',sn[:,jj].mean(),'p',(1+sum(sn[:,jj]>=so[jj]))/(B+1))
# Test the boundary plane associated with 308 pairs specifically; full span null accounts for all 8 relations on this plane.
ss=(sn-sn.mean(0))/sn.std(0); j=int(np.argmax(sz[:8]));print('308-pair plane strongest',names[j],so[j],sn[:,j].mean(),'family p',(1+sum(ss[:,:8].max(1)>=sz[j]))/(B+1))
print('Cross zero counts by central-plane class',[(i,int((np.sum(np.indices((9,9,9))==4,axis=0).ravel()==i).sum()),int(((np.sum(np.indices((9,9,9))==4,axis=0).ravel()==i)&(c==0)).sum())) for i in range(4)])
print('Controls rotate each physical page independently, retain its rune sequence and inventory. These are conditional exploratory tests, not evidence of authorship.')
# Direct artwork check, using thresholded largest connected components in side margins.
import cv2
from PIL import Image
from io import BytesIO
art=[]
for p in json.loads(Z.read(ns[7]))['pages']:
 im=np.array(Image.open(BytesIO(Z.read(ns[7].rsplit('/',1)[0]+'/'+p['filename']))).convert('L'))
 masks=[]
 for l,r in [(0,600),(1800,2400)]:
  mask=(im[:,l:r]<100).astype('uint8');n,lab,stats,ctr=cv2.connectedComponentsWithStats(mask,8);i=1+np.argmax(stats[1:,4]);masks.append(lab==i)
 left,right=masks;rr=right[::-1,::-1];art.append(masks);print('art page',p['number'],'full-page 180 degree IoU',float((left&rr).sum()/(left|rr).sum()))
print('page1 vs page2 left cross exact mask',np.array_equal(art[1][0],art[2][0]),'right',np.array_equal(art[1][1],art[2][1]))
