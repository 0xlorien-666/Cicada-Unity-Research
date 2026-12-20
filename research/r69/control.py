from PIL import Image
import numpy as np
from scipy.ndimage import maximum_filter,label
for p in [3,4,5,6,7,26,40,53,54,55]:
 a=np.asarray(Image.open(f'r{57 if p in (26,40,53) else 56}/p{p}.jpg').convert('L'))
 u=a[:,:570]<128;v=a[:,::-1][:,:570]<128
 for tol in [1,2]:
  out=[]
  for f,g in [(u,v),(v,u)]:
   d=f&~maximum_filter(g,2*tol+1)
   lab,n=label(d,np.ones((3,3)))
   z=np.bincount(lab.ravel())[1:]
   out.append((int(f.sum()),int(d.sum()),int((z>10).sum()),int(z.max(initial=0))))
  print(p,tol,out)
