import numpy as np
from scipy import ndimage as nd, optimize
from PIL import Image
import sys
def scan(file,y):
 return 255.-np.asarray(Image.open(file).convert('L').crop((600,y,1800,y+1200)),float)
A=scan(sys.argv[1],2050)[::5,::5]
B=scan(sys.argv[2],1350)
Y,X=np.indices(A.shape)*5
for t in (15,30):
 mask=nd.binary_fill_holes(nd.binary_closing(B>t,iterations=3))
 z=mask.reshape(240,5,240,5).mean((1,3))*255.
 for sign in (1,-1):
  def pred(p):
   sx,sy,dx,dy,s,g=p
   return g*nd.map_coordinates(nd.gaussian_filter(z,s/5),[(600+(Y-600-dy)/sy-2)/5,(600+sign*(X-600-dx)/sx-2)/5],order=1)
  fit=(X>=225)&(X<975)&(Y<800)
  test=(~fit)&(Y<800)
  def err(p):return ((pred(p)-A)[fit]**2).mean()
  p=optimize.minimize(err,[1,1,0,0,35,1],bounds=[(.75,1.25)]*2+[(-100,100)]*2+[(15,80),(.4,2)],method='L-BFGS-B').x
  P=pred(p)
  def cc(m):return np.corrcoef(P[m],A[m])[0,1]
  print(t,sign,p.round(3),round(cc(fit),4),round(cc(test),4),round(cc(Y>=800),4),round(P[:,22].max(),2),round(P[:,21].max(),2))
