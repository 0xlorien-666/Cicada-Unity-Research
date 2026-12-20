from PIL import Image
import numpy as np
def read(p,x,y,w,h):
 return np.array(Image.open(f'r{57 if p==53 else 56}/p{p}.jpg').convert('L').crop((x,y,x+w,y+h)),int)
a=read(53,1758,2725,8,64)
b=read(55,1824,2792,8,64)
c=read(54,1824,2792,8,64)
print('baseline',c.min(),c.max(),'unequal',np.sum(c!=b))
print('intensity difference percentiles',np.percentile(abs(b-c)[b!=c],[0,25,50,75,90,95,100]))
print('delta <=5, <=10',*[np.sum((c!=b)&(abs(b-c)<=i)) for i in [5,10]])
for t in [60,100,128,155,200,245]:
 print(t,(a<t).sum(),(b<t).sum(),((a<t)^(b<t)).sum())
for k in np.flatnonzero(np.any((a<128)|(b<128),axis=1)):
 print(k+2792,a[k].tolist(),b[k].tolist())
print('max diff',abs(a-b).max())
for i in range(0,64,8):print(2792+i,(b[i:i+8]!=c[i:i+8]).sum(),b[i:i+8].min())
for p in [53,55]:
 x,y=(620,2680) if p==53 else (686,2747)
 z=read(p,x,y,1160,440)
 for t in [100,128,200]:
  j,i=np.where(z<t);print('bounds',p,t,i.min()+x,i.max()+x,j.min()+y,j.max()+y)
