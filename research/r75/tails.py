import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
m=np.load('r59/m.npy')
def read(f):return 255.-np.asarray(Image.open(f).convert('L'),float)
p=read('r57/p26.jpg');a=read('r56/p14.jpg')
for i in range(180,240,10):
 r=m[i:i+10].mean(0)
 y=np.rint(1170.848+np.arange(i,i+10)*2.5982).astype(int)
 x=np.rint(19.669+np.arange(230)*2.58965).astype(int)
 q=p[np.ix_(y,x)].mean(0)/255
 print(i,*[find_peaks(gaussian_filter1d(z,1.5),distance=4,prominence=.02)[0].tolist() for z in [r,q]])
for y in range(2050,2440,20):
 s=a[y:y+10,960:1370].mean(0)
 print(y,(find_peaks(gaussian_filter1d(s,2),distance=8,prominence=45)[0]+960).tolist())
