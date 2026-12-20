from PIL import Image
import numpy as np
a=np.array(Image.open('r56/p57.jpg').convert('L').crop((690,1970,1750,3170)))<128
for axis in [0,1]:
 e=np.unique(np.where(np.diff(a,axis=axis))[axis]+1)
 k=np.rint((e-e[0])/4.165);n=int(k[-1]);solutions=[]
 for size in range(n,n+301):
  for span in range(int(size*4.163),int(size*4.167)+1):
   step=span/size;res=e-k*step
   if np.ptp(res)>1:continue
   for margin in range(size-n+1):
    edges=np.floor((k+margin)*step+.5).astype(int)
    if np.ptp(edges-e)==0:solutions.append((size,span,margin,size-n-margin,int(e[0]-edges[0])))
 print('axis',axis,'matches',len(solutions),'first',solutions[:8])
