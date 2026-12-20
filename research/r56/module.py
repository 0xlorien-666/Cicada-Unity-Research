from pathlib import Path
import numpy as np
from PIL import Image
import hashlib
S={0:'abab573f7a3786f46fe4fab17d5f2dcf2476136b',1:'7b7905574bcc712a9ea8b7ca60c690a1f99314c5',2:'2936b21db3e1fc3ead8915185d58cab351dcb566',3:'3a7badc18e859868ef28d5b8b81bfde38e0ebbde',4:'9cc256b5356a9382713214324dbce89ba02b01b0',5:'d80bf744990eb4263c2137fb3ba13dbe775c0fa5',6:'f442a9333c78e39bef3f53487ca24dac0c7942de',7:'2b4e09dbad1a9c602a2919864b1a84f49d7ff501',54:'5658a7f992c06ac7191f275cf32be2ce35b59754',55:'ee00cd34013fe3a5c6808650abb6d3206b6f1b13'}
def get(p):
 data=Path(f'r56/p{p}.jpg').read_bytes();assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==S[p]
 a=np.array(Image.open(f'r56/p{p}.jpg').convert('L'));return a[:,:576],a[:,1824:]
def reg(a,t):
 y,x=np.where(a<t);return a[y.min():y.max()+1,x.min():x.max()+1]<t,np.array([x.min(),y.min(),x.max(),y.max()])
def iou(a,b):
 h=max(a.shape[0],b.shape[0]);w=max(a.shape[1],b.shape[1]);A=np.zeros((h,w),bool);B=A.copy();A[:a.shape[0],:a.shape[1]]=a;B[:b.shape[0],:b.shape[1]]=b;return (A&B).sum()/(A|B).sum()
ops=[lambda x:x,lambda x:x[:,::-1],lambda x:x[::-1,:],lambda x:x[::-1,::-1]]
SIG=[(1,1),(-1,1),(1,-1),(-1,-1)];names=['I','H','V','R180']
for grp in [[0,1,2],[3,4,5,6,7],[54,55]]:
 print('MODULE',grp)
 ref=get(grp[0])
 for p in grp:
  L,R=get(p); print('page',p,'identical native L/R to first',np.array_equal(L,ref[0]),np.array_equal(R,ref[1]))
  for t in [80,100,130]:
   l,a=reg(L,t);r,b=reg(R,t);b+=np.array([1824,0,1824,0]);sc=np.array([iou(f(l),r) for f in ops]);k=sc.argmax();sg=np.array(SIG[k]);shift=b[:2]-np.where(sg==1,a[:2],-a[2:]); print(t,'bboxes',a.tolist(),b.tolist(),'scores',np.round(sc,6).tolist(),'best',names[k],'native affine sign',sg.tolist(),'offset',shift.tolist())
