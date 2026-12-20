import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.signal import fftconvolve
def get(path):return 255.-np.asarray(Image.open(path).convert('L'),float)
p=get('r57/p26.jpg');q=get('r56/p57.jpg')[1970:3170,690:1750]
p[:,590:1810]=0 # exclude adjacent body type, as in R57
def cc(a,b):return np.corrcoef(a.ravel(),b.ravel())[0,1]
def fit(src,target):
 def box(z):
  s=np.pad(z,((1,0),(1,0))).cumsum(0).cumsum(1);i,j=target.shape;return s[i:,j:]-s[i:,:-j]-s[:-i,j:]+s[:-i,:-j]
 score=fftconvolve(src,(target-target.mean())[::-1,::-1],mode='valid')/np.sqrt((box(src**2)-box(src)**2/target.size)*np.sum((target-target.mean())**2))
 i,j=np.unravel_index(score.argmax(),score.shape)
 return i-20,j-20
Y,X=np.mgrid[-20:320,-20:285]
for sigma in [4,2,8]:
 u=gaussian_filter(q,sigma)[::4,::4];v=gaussian_filter(p,sigma)
 print('blur',sigma)
 for name,cx,cy,d in [('UL',312,1320,1),('UR',2040,1320,1),('LL',317,2257,-1),('LR',2045,2257,-1)]:
  for h in [1,-1]:
   z=map_coordinates(v,[cy+d*(Y-75)*2.5,cx+d*h*(X-132)*2.5],order=1)
   scores=[]
   for (a,b),(c,e) in [((16,117),(148,250)),((148,250),(16,117))]:
    i,j=fit(z[15:175,a:b+40],u[15:135,a:b])
    scores.append((4*i,4*j,round(cc(z[35+i:155+i,20+j+c:20+j+e],u[15:135,c:e]),4)))
   print(name,h,scores,round(np.mean([s[-1] for s in scores]),4))
