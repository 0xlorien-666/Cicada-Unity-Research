import numpy as np
from PIL import Image
def get(path):return Image.open(path).convert('L')
old=get('r64/old.jpg')
a=get('r57/p53.jpg');b=get('r56/p55.jpg')
def cc(x,y):
 x=x-x.mean();y=y-y.mean();return (x*y).sum()/np.sqrt((x*x).sum()*(y*y).sum())
for im in [old,a.crop((620,2680,1780,3120)),b.crop((686,2747,1846,3187))]:
 y,x=np.where(np.array(im)<128);print('bounds',x.min(),y.min(),x.max(),y.max())
def sample(im,x,y):return np.array(im.crop((x,y,x+1200,y+729)),float)
train=np.s_[180:380,15:495]
for filt in [Image.Resampling.BILINEAR,Image.Resampling.BICUBIC,Image.Resampling.LANCZOS]:
 t=np.array(old.resize((1200,729),filt),float)
 sc,y=max((cc(t[train],sample(a,600,y)[train]),y) for y in range(2500,2531))
 print(filt.name,'left train',sc,y)
 for im,x,v in [(a,600,y),(b,666,y+67)]:
  z=sample(im,x,v)
  for name,sl in [('right',np.s_[180:500,710:1180]),('body',np.s_[180:610,495:710]),('whole',np.s_[180:610,15:1180])]:
   m=t[sl];n=z[sl];u=m<128;w=n<128
   print(name,round(cc(m,n),6),'IoU',round((u&w).sum()/(u|w).sum(),6),'MAE',round(abs(m-n).mean(),3))
