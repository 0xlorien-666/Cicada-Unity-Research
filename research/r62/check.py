from PIL import Image
import numpy as np,hashlib
def read(p):return Image.open(f'r{57 if p in (40,53) else 56}/p{p}.jpg').convert('RGB')
def sha(x):return hashlib.sha256(x.tobytes()).hexdigest()
images={p:read(p) for p in [40,53,54,55]}
for box in [(0,770,570,2850),(1830,770,2400,2850),(0,0,576,3600),(1824,0,2400,3600)]:
 for p,im in images.items():
  x=np.asarray(im.crop(box))
  if p==40:first=x
  print(box,p,sha(x),np.any(x!=first,axis=2).sum())
a=images[53].crop((620,2680,1780,3120));b=images[55].crop((686,2747,1846,3187))
for mode in ('RGB','L'):
 x=np.asarray(a.convert(mode));y=np.asarray(b.convert(mode));print(mode,sha(x),sha(y),np.any(x!=y,axis=-1).sum() if mode=='RGB' else (x!=y).sum())
d=np.abs(x.astype(int)-y);print('max',d.max(),'95%,99%',np.percentile(d,[95,99]))
for t in [60,100,128,155,200]:
 u=x<t;v=y<t;print(t,'ink',u.sum(),v.sum(),'union',(u|v).sum(),'disagree',(u^v).sum(),'iou',(u&v).sum()/(u|v).sum())
print('maxloc',np.unravel_index(d.argmax(),d.shape))
