from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
import numpy as np
def get(p):return 255.-np.asarray(Image.open(p).convert('L'),float)
p=get('r57/p26.jpg')[1100:1790,:590]
q=get('r56/p57.jpg')[1970:3170,690:1750]
def cc(a,b):return np.corrcoef(a.ravel(),b.ravel())[0,1]
Y,D=np.mgrid[60:540:4,64:465:4]
def residual(a,b):
 z=(a+b)*.5
 dy,dx=np.gradient(z)
 h=np.column_stack([w.ravel() for w in [np.ones_like(z),dx,dx*(Y-300),dy*D]])
 return ((a-b).ravel()-h@np.linalg.lstsq(h,(a-b).ravel(),rcond=None)[0]).reshape(a.shape)
for sigma in [4,2,8]:
 u=gaussian_filter(q,sigma);v=gaussian_filter(p,sigma)
 for offset in [0,-4,4]:
  src=[];tgt=[]
  for s in [1,-1]:
   X=528+offset+s*D
   src.append(map_coordinates(v,[220+(Y-300)/1.6,312+(X+4-528)/1.6],order=1))
   tgt.append(u[Y,X])
  a,b=src[0]-src[1],tgt[0]-tgt[1]
  r,t=residual(*src),residual(*tgt)
  scores=[cc(r,np.roll(t,i,axis=0)) for i in range(len(r))]
  print('blur axis',sigma,1218+offset,'raw, adjusted',round(cc(a,b),4),round(scores[0],4),'rank',sum(x>=scores[0] for x in scores),'/',len(scores),'best shift',np.argmax(scores))
  if sigma==4 and offset==0:
   for key,m,n in [('raw',a,b),('adjusted',r,t)]:
    z=np.abs(m);print(key,'coords left,right,y and differences')
    for j in range(6):
     pos=np.unravel_index(z.argmax(),z.shape);y=int(Y[pos]);d=int(D[pos])
     print(1218-d,1218+d,1970+y,round(float(m[pos]),2),round(float(n[pos]),2))
     z[(D-d)**2+(Y-y)**2<80**2]=0
