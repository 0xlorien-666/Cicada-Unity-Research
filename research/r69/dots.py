import numpy as np,itertools
from PIL import Image
from scipy.ndimage import label,find_objects,binary_dilation
def get(p):return np.array(Image.open(f'r{57 if p in [40,53] else 56}/p{p}.jpg').convert('L'))
def dots(a,th):
 l,n=label(a<th,np.ones((3,3)));out=[]
 for y,x in find_objects(l):
  h=y.stop-y.start;w=x.stop-x.start
  if 10<h<110 and .8<w/h<1.2 and (y.start>2700 if p==7 else x.start<600 or x.start>1800) and (a[y,x]<th).mean()>.5:out.append((x.start+(w-1)/2,y.start+(h-1)/2))
 return np.array(out)
for p in [7,40,53,54,55]:
 a=get(p)
 for th in [100,128,160]:
  pts=dots(a,th);print(p,th,len(pts),pts.tolist() if th==128 else '')
  if th==128 and p==7:A=pts
  if p!=7:
   u=a[:,:576]<th;v=a[:,::-1][:,:576]<th
   if th==128:B=pts[pts[:,0]>1800]
   if p!=55:continue
   for f,g in [(u,v),(v,u)]:
    for k in [3,6]:
     diff=f&~binary_dilation(g,np.ones((3,3)),iterations=k)
     j,i=np.where(diff)
     print('left' if f is u else 'right',k,len(i), 'of',f.sum(),(i.min(),i.max(),j.min(),j.max()) if len(i) else '')
     if th==128 and k==6:
      lab,n=label(diff,np.ones((3,3)))
      print([(s.start,t.start,t.stop,t.stop-t.start,s.stop-s.start) for s,t in find_objects(lab) if s.stop-s.start>5])
def norm(x):
 x=x-x.mean(0)
 return x/np.linalg.norm(x)
a=norm(A);b=norm(B)
print('rms aspect',*[np.linalg.svd(z,compute_uv=False) for z in (a,b)])
print('best normalized distance',min(np.sqrt(max(0,2-2*np.linalg.svd(a.T@b[list(q)],compute_uv=False).sum())) for q in itertools.permutations(range(5))))
for p in [40,53,54,55]:
 a=get(p)
 for th in [60,100,128,160,200]:
  u=a[:,:570]<th;v=a[:,::-1][:,:570]<th
  D=lambda t:binary_dilation(t,np.ones((3,3)),iterations=2)
  left=u&~D(v);right=v&~D(u)
  lab,n=label(right,np.ones((3,3)))
  print('only',p,th,left.sum(),right.sum(),n,sorted(np.bincount(lab.ravel())[1:].tolist(),reverse=True)[:4])
  if th==128:
   for j,i in find_objects(lab):
    print('component',2399-i.stop+1,j.start,2399-i.start,j.stop-1)
