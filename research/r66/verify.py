import ctypes as c
import numpy as np
from scipy.signal import correlate
from scipy.ndimage import gaussian_filter
m=np.load('r59/m.npy')
lib=c.CDLL('libglib-2.0.so.0')
def fn(name,ret,*args):
 f=getattr(lib,name);f.restype=ret;f.argtypes=args;return f
P,U,I=c.c_void_p,c.c_uint32,c.c_int32
new=fn('g_rand_new_with_seed',P,U);draw=fn('g_rand_int',U,P);rang=fn('g_rand_int_range',I,P,I,I);free=fn('g_rand_free',None,P)
g=new(314159265)
r=[]
for i in range(340):
 h=new(draw(g));r.append([rang(h,0,255) for j in range(340)]);free(h)
free(g)
r=np.array(r)
z=r[3:265,24:254]
for x in range(0,230,20):
 a=m[:,x:x+20];b=z[:,x:x+20][a]; print(x,len(b),round(b.mean(),2) if len(b) else None)
for j in [np.s_[:,:115],np.s_[:,115:]]:
 a=m[j]; b=z[j]
 print('ink bg',a.sum(),b[a].mean(),b[~a].mean())
 for dy,dx in [(0,0),(1,0),(-1,0),(0,-1),(0,1)]: print(dy,dx,r[3+dy:265+dy,24+dx:254+dx][j][a].mean())
 for i in [16,32,64]: print(i,(b[a]<i).sum(),(b[~a]<i).sum())
for j in [np.s_[:,:115],np.s_[:,115:]]:
 a=m[j]; b=z[j]
 for dy,dx in [(0,0),(1,0),(-1,0),(0,-1),(0,1)]:
  s=r[3+dy:265+dy,24+dx:254+dx][j]
  w=t=n=0
  for k in (0,1):
   q,v=[np.diff(i.astype(int),axis=k) for i in [a,s]]
   w+=(q*v<0).sum();t+=((q!=0)&(v==0)).sum();n+=(q!=0).sum()
  print('pairs',dy,dx,w,t,n,w/(n-t))
