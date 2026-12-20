import numpy as np
from scipy.signal import oaconvolve
from scipy.ndimage import gaussian_filter
m=np.load('r59/m.npy')
seed=np.random.RandomState(314159265).randint(2**32,size=4096)
r=np.array([np.random.RandomState(i).randint(2**32,size=4325,dtype='uint32')%255 for i in seed],np.uint8)
r=np.r_[r,r[:261]]
for v in [m,~m]:
 train=v[:,:115].astype('f')
 train-=gaussian_filter(train,3)
 c=oaconvolve(r.astype('f'),train[::-1,::-1],mode='valid')[:4096,:4096]
 y,x=np.unravel_index(c.argmin(),c.shape)
 print('row col',y,x,'z',(c.min()-c.mean())/c.std(),flush=True)
 b=r[y:y+262,x:x+230]
 for j in [np.s_[:,:115],np.s_[:,115:],np.s_[:,:]]:
  z=b[j][m[j]]
  print(len(z),z.mean(),np.percentile(z,[0,10,25,50,75,90,100]),'background',b[j][~m[j]].mean(),flush=True)
