from PIL import Image
from scipy import ndimage as nd
import numpy as np
def read(p,box):
 return 255.-np.array(Image.open(f'r{57 if p in [23,26,40,53] else 56}/p{p}.jpg').convert('L').crop(box),float)
def cc(a,b):return np.corrcoef(a.ravel(),b.ravel())[0,1]
a=read(32,(600,2050,1800,3250))
b=read(55,(600,1350,1800,2550))
def gaps(x):
 if x.max()<20:return []
 z=x<.4*x.max()
 return [(i+j-1)/2 for i,j in np.flatnonzero(np.diff(np.r_[0,z.astype(int),0])).reshape(-1,2) if i>0 and j<len(x) and j-i>=60]
def test(a,b):
 n=m=h=0
 for y in range(200,721,40):
  u,v=gaps(a[y]),gaps(b[y]);n+=len(u);m+=len(v)
  h+=sum(any(abs(i-j)<=30 for j in v) for i in u)
 return n,m,h
# 4x block average, sigma in native pixels
def reduce(x):return x.reshape(300,4,300,4).mean((1,3))
U=reduce(a);Y,X=np.indices(U.shape)
for t in [15,30]:
 mask=b>t
 fill=nd.binary_fill_holes(nd.binary_closing(mask,iterations=3))
 for kind,z in [('outline',mask),('filled',fill)]:
  bank=[(s,nd.gaussian_filter(reduce(z)*255,s/4)) for s in [20,35,50,65,80]]
  for mirrored in [False,True]:
   pred=np.zeros_like(U);scores=[];sigmas=[]
   for y in [0,100]:
    for x in [0,100,200]:
     dist=np.maximum(abs(X-x-49.5),abs(Y-y-49.5))
     tr=(dist>64.5)&(Y<200);te=(dist<50)
     best=-2
     for s,V in bank:
      V=V[:,::-1] if mirrored else V
      c=cc(U[tr],V[tr])
      if c>best:
       best=c;sig=s;win=V
     slope,off=np.polyfit(win[tr],U[tr],1);pred[te]=slope*win[te]+off
     scores.append(round(float(cc(pred[te],U[te])),3));sigmas.append(sig)
   print(t,kind,'mirrored',mirrored,'sigma',sigmas,'tiles',scores,'pooled',round(cc(pred[:200],U[:200]),3),'RMSE',round(np.mean((pred[:200]-U[:200])**2)**.5,2))
   print('gap counts observed predicted matched',test(a,np.repeat(np.repeat(pred,4,0),4,1)))
c=read(53,(620,2680,1780,3120));d=read(55,(686,2747,1846,3187))
for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]:
 e=np.roll(d,(i,j),(0,1));print('shift',i,j,'corr',round(cc(c,e),6),'detail',round(cc(c-nd.gaussian_filter(c,2),e-nd.gaussian_filter(e,2)),6))
for p in [26]:
 L=read(p,(0,0,580,3600));R=read(p,(1820,0,2400,3600))
 print('p26 margin corr I H V R',*[round(cc(L,z),4) for z in [R,R[:,::-1],R[::-1],R[::-1,::-1]]])
# Follow-up fixed 35px control, no tile seams, no fitted contrast
for t in [15,30]:
 mask=b>t
 for kind,z in [('outline',mask),('filled',nd.binary_fill_holes(nd.binary_closing(mask,iterations=3)))]:
  sm=nd.gaussian_filter(reduce(z)*255,35/4)
  v=np.repeat(np.repeat(sm,4,0),4,1)
  print('fixed35',t,kind,test(a,v),test(a,v[:,::-1]))
for p,box in [(26,(0,1000,580,2600)),(26,(1820,1000,2400,2600)),(57,(600,1800,1800,3300))]:
 im=read(p,box)
 y,x=np.where(im>25);print(p,box,'bbox',x.min(),x.max(),y.min(),y.max())
