import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt as dist
from itertools import permutations
def get(p):return 255.-np.array(Image.open(f'r{57 if p in [40,53] else 56}/p{p}.jpg').convert('L'))
for p in [40,53,54,55]:
 a=get(p)
 b=a[:,::-1]
 print(p)
 for x,y in [(395.5,1476.5),(379.5,1540.)]:
  Y,X=np.mgrid[int(y)-18:int(y)+19,int(x)-18:int(x)+19]
  L=a[Y,X];R=b[Y,X]
  d=np.hypot(X-x,Y-y)
  mask=(R>=128)&(d<17)
  edge=dist(mask)-dist(~mask)
  print(x,y,'max',L[d<17].max(),'right core',R[d<5].mean())
  for name,sel in [('core',d<5),('rim',abs(edge)<=2),('outer',(edge< -4)&(d<17))]:
   print(name,sel.sum(),round(L[sel].mean(),3),round(R[sel].mean(),3),int((L[sel]>10).sum()))
  if p!=55:continue
  for j in range(0,18,2):
   s=(d>=j)&(d<j+2)
   print(j,round(L[s].mean(),2),round(R[s].mean(),2))
  print('by right darkness')
  for lo,hi in [(0,5),(5,30),(30,100),(100,155),(155,225),(225,250),(250,256)]:
   s=(R>=lo)&(R<hi)&(d<17)
   print(lo,hi,s.sum(),round(L[s].mean(),2))
B=np.array([[2003.5,1476.5],[2032.5,1497.5],[2019.5,1540],[1979.5,1534],[1974.5,1498.5]])
t=np.exp(2j*np.pi*np.arange(5)/5);q=B[:,0]+1j*B[:,1];w=q-q.mean();h=np.mean(w/t)
print('pentagon radius',abs(h),'RMS departure',np.sqrt(np.mean(abs(w-h*t)**2)),'side lengths',abs(np.roll(q,-1)-q))
