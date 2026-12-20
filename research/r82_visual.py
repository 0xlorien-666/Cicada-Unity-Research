from PIL import Image
import numpy as np
from pathlib import Path
import sys,hashlib
def read(p):
 b=Path(sys.argv[1])/f'p{p}.jpg'
 data=b.read_bytes()
 print(p,hashlib.sha1(b'blob %d\0'%len(data)+data).hexdigest())
 return np.array(Image.open(b).convert('L'))
def edges(a):return np.hstack((a[:,:540],a[:,-540:]))
for group in (range(24,27),range(40,56)):
 ref=edges(read(group[0]))
 for p in group[1:]:
  d=np.abs(edges(read(p)).astype(int)-ref)
  print('differences',p,np.count_nonzero(d),d.max(),(d>20).sum())
def trim(a):
 y,x=np.where(a<100)
 return a[y.min():y.max()+1,x.min():x.max()+1]
cross=trim(read(22)[2100:2800,500:1900])
print('target',cross.shape)
for p in range(3):
 a=read(p)
 for z in (a[:2000,-570:],a[1600:,:570]):
  for k in (1,3):
   b=trim(np.rot90(z,k))
   im=np.asarray(Image.fromarray(b).resize(cross.shape[::-1],Image.Resampling.LANCZOS))
   print(p,k,b.shape,round(float(np.corrcoef(im.ravel(),cross.ravel())[0,1]),5))

a,b=[255.-read(i) for i in (24,25)]
for x in (0,1860):
 for y in (1150,1780):
  s=a[y:y+630,x:x+540]
  t=b[y:y+630,x:x+540]
  def corr(u,v):return np.corrcoef(u.ravel(),v.ravel())[0,1]
  print(x,y,corr(s,t),max((float(corr(s,np.roll(t,(i,j),(0,1)))),i,j) for i in [-1,0,1] for j in [-1,0,1]))
