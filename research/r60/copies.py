import numpy as np
from PIL import Image
from scipy.signal import fftconvolve
p=255.-np.asarray(Image.open('r57/p26.jpg').convert('L'),float)
a=p[1100:1789,:590];b=p[1100:1789,1810:];c=p[1789:2478,:590][::-1,::-1];d=p[1789:2478,1810:][::-1,::-1]
for i,u in enumerate([a,b,c,d]):
 for j,v in enumerate([a,b,c,d]):
  if j<=i:continue
  z=fftconvolve(u,v[::-1,::-1]);y,x=np.unravel_index(z.argmax(),z.shape);print(i,j,y-688,x-589,round(float(z.max()/np.sqrt((u*u).sum()*(v*v).sum())),6))
