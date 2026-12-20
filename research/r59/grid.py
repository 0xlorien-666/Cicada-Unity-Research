from PIL import Image
import numpy as np,hashlib
def crop(p,box):
 path=f'r{57 if p in [26,53] else 56}/p{p}.jpg'
 b=open(path,'rb').read()
 print(p,hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest(),end=' ')
 return np.array(Image.open(path).convert('L').crop(box))<128
for p,box in [(2,(750,2500,1800,2900)),(14,(960,2020,1880,2680)),(26,(0,1100,590,1790)),(27,(600,400,1800,910)),(53,(620,2680,1780,3120)),(55,(686,2747,1846,3187)),(0,(0,0,576,3600)),(4,(0,0,576,3600)),(10,(0,0,576,3600)),(57,(600,650,1800,1870)),(57,(690,1970,1750,3170))]:
 a=crop(p,box);out=[];axes=[]
 for axis,step in enumerate([4.16619,4.16363]):
  e=np.unique(np.where(np.diff(a,axis=axis))[axis]+1)
  c=np.exp(2j*np.pi*e/step).mean();phase=np.angle(c)*step/(2*np.pi)
  d=abs(e-phase-step*np.rint((e-phase)/step))
  out.append((len(e),int(np.diff(e).min()),round(float((d<.6).mean()),3)))
  if p==57 and box[0]==690:
   k=np.rint((e-e[0])/step);s=e-k*step;edges=np.rint((s.min()+s.max())/2+np.arange(int(k[-1])+1)*step).astype(int);axes.append(edges)
 print('Y X',out)
Y,X=axes
M=a[np.ix_(Y[:-1],X[:-1])]
target=a[Y[0]:Y[-1],X[0]:X[-1]]
print('raster',M.shape,M.sum(),'exact check',np.sum(M.repeat(np.diff(Y),0).repeat(np.diff(X),1)!=target))
print('simple nearest differences',np.sum(np.array(Image.fromarray(M).resize((958,1092),Image.Resampling.NEAREST))!=target))
np.save('r59/m.npy',M)
