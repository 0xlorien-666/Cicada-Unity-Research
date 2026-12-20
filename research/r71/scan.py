exec(open("r70/test.py").read().split("for p in [40")[0])
from scipy.ndimage import label,find_objects,maximum_filter
for p in [3,4,5,6,7,40,53,54,55]:
 a=get(p);L=a[:,:570];R=a[:,::-1][:,:570]
 for side,w in [('L',L),('R',R)]:
  free=maximum_filter(w,17)<80
  for t in [10,15]:
   # Connect nearly touching gray fragments in the blank margin.
   mask=(w>t)&free
   lab,n=label(maximum_filter(mask,5),np.ones((3,3)))
   areas=np.bincount(lab[mask],minlength=n+1)
   ix=np.argsort(-areas)[:5]; boxes=find_objects(lab)
   print(p,side,t,[(int(areas[i]),boxes[i-1][1].start,boxes[i-1][0].start) for i in ix if areas[i]>0])
