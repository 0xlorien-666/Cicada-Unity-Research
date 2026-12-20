# exploratory after seeing p26 and p57 images: same 1.8x-ish scale? fit upper half and evaluate lower half.
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.signal import fftconvolve
def read(p,box):return 255.-np.array(Image.open(f'r{57 if p==26 else 56}/p{p}.jpg').convert('L').crop(box),float)
def cc(a,b):return np.corrcoef(a.ravel(),b.ravel())[0,1]
l=read(26,(0,1100,590,2500));r=read(26,(1810,1100,2400,2500))
for q in []:
 c=fftconvolve(l,q[::-1,::-1],mode='full');y,x=np.unravel_index(c.argmax(),c.shape);print('shift x y and normalized similarity',x-589,y-1399,round(c.max()/np.sqrt((l*l).sum()*(q*q).sum()),6))
a=read(57,(690,1970,1750,3170))
# normalized template match by full upper panel, no tail in fitting. p26 top half is 700px, center x310. p57 center x530.
def shrink(a):return gaussian_filter(a,4)[::4,::4]
u=shrink(a);y,x=np.indices(u.shape);L=shrink(l)
for refl in [1,-1]:
 best=(-1,)
 for scale in np.arange(1.5,2.11,.025):
  yy=(y-75)/scale+55;xx=(x-132)*refl/scale+78
  w=map_coordinates(L,[yy,xx],order=1,mode='constant')
  crop=u[15:135,15:-15];src=w[:150];cov=fftconvolve(src,(crop-crop.mean())[::-1,::-1],mode='valid')
  def box(z):
   s=np.pad(z,((1,0),(1,0))).cumsum(0).cumsum(1);i,j=crop.shape;return s[i:,j:]-s[i:,:-j]-s[:-i,j:]+s[:-i,:-j]
  sc=cov/np.sqrt((box(src**2)-box(src)**2/crop.size)*np.sum((crop-crop.mean())**2));i,j=np.unravel_index(sc.argmax(),sc.shape)
  if sc[i,j]>best[0]:best=(sc[i,j],scale,i-15,j-15,w)
 v,s,i,j,w=best;print('orientation scale shift(y,x) upper corr lower corr',refl,round(s,4),i*4,j*4,round(v,4),round(cc(u[150:250,15:-15],w[150+i:250+i,15+j:250+j]),4))
# At selected upright solution compare stipple away from central 120px, aligned vs left/right mirrored. Mean raw darkness at inked vs background positions.
w=map_coordinates(L,[(y-75)/1.6+55,(x+1-132)/1.6+78],order=1,mode='constant')
q=(abs(x-132)>15)&(y>=15)&(y<135)&(x>15)&(x<250)
print('off-axis wings original vs flipped correlation',cc(u[q],w[q]),cc(u[q],w[:,::-1][q]))
for lo,hi in [(0,2),(2,10),(10,30),(30,256)]:
 sel=q&(w>=lo)&(w<hi);print('source darkness',lo,hi,sel.sum(),'p57 mean',round(float(u[sel].mean()),3))
