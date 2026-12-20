import glob,numpy as np
from PIL import Image
from scipy.signal import fftconvolve
def read(path):
 im=Image.open(path).convert('L')
 return 255.-np.asarray(im.resize((600,900),Image.Resampling.BOX),float)
t=read('r57/p26.jpg')[295:423,35:125]
def scan(a,t):
 h,w=t.shape
 def win(b):
  s=np.pad(b,((1,0),(1,0))).cumsum(0).cumsum(1)
  return s[h:,w:]-s[:-h,w:]-s[h:,:-w]+s[:-h,:-w]
 r=win(a*a)-win(a)**2/t.size
 z=fftconvolve(a,t[::-1,::-1]-t.mean(),mode='valid')/np.sqrt(np.maximum(1,r)*np.sum((t-t.mean())**2))
 return round(float(z.max()),4)
out=[]
for f in glob.glob('r5[67]/p*.jpg'):
 a=read(f);u=[scan(x,t) for m in (a[:,:150],a[:,-150:]) for x in (m,m[::-1,::-1])]
 out.append((max(u),f,u))
for item in sorted(out,reverse=True):print(item)
