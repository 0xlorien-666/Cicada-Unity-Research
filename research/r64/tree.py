import numpy as np
from PIL import Image
from scipy.ndimage import binary_closing,binary_fill_holes,gaussian_filter,map_coordinates
from scipy.optimize import least_squares
def read(p,box):return 255.-np.asarray(Image.open(f'r56/p{p}.jpg').convert('L').crop(box),float)
def cc(a,b):return np.corrcoef(a.ravel(),b.ravel())[0,1]
def reduce(a):return a.reshape(300,4,300,4).mean((1,3))
u=reduce(read(32,(600,2050,1800,3250)));v=read(55,(600,1350,1800,2550))
Y,X=np.indices(u.shape,dtype=float)
for t in [15,30]:
 for fill in [True,False]:
  m=v>t
  if fill:m=binary_fill_holes(binary_closing(m,iterations=3))
  z=reduce(m)*255
  for flip in [1,-1]:
   for side in [-1,1]:
    tr=(Y<200)&((X-149.5)*side>15)&(X%3==0)&(Y%3==0)
    te=(Y<200)&((149.5-X)*side>15)
    def model(k,sel):
     dx,dy,sx,sy,blur,gain,base=k
     return base+gain*map_coordinates(gaussian_filter(z,blur),[149.5+(Y[sel]-149.5-dy)/sy,149.5+flip*(X[sel]-149.5-dx)/sx],order=1)
    fit=least_squares(lambda k:model(k,tr)-u[tr],[0,0,1,1,9,1,0],bounds=([-20,-20,.85,.85,4,.1,-20],[20,20,1.15,1.15,22,5,20]),max_nfev=35)
    print(t,fill,flip,side,'held',round(cc(model(fit.x,te),u[te]),4),'fit',fit.x.round(3))
