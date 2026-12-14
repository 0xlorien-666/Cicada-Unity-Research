from pathlib import Path
import zipfile,io,json
import numpy as np,pandas as pd,cv2
from PIL import Image
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
R=Path(__file__).parent
with zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip') as z:
 im={p:np.array(Image.open(io.BytesIO(z.read(f'page_{p}.jpg'))).convert('L')) for p in range(40,56)}
# measure two independent left/right vine patches; search +/-100 pixels around known placement, no runes used
patches=[(90,850,470,1550),(1940,850,2300,1550),(90,1750,470,2550),(1940,1750,2300,2550)]
print('Vine border registration (dx,dy,normalized correlation), source p53')
for p in im:
 ans=[]
 for x,y,X,Y in patches:
  m=100; x0=max(0,x-m); y0=y-m;X0=min(2400,X+m);Y0=Y+m
  a=im[53][y:Y,x:X];b=im[p][y0:Y0,x0:X0];v=cv2.matchTemplate(b,a,cv2.TM_CCOEFF_NORMED);_,sc,_,(u,w)=cv2.minMaxLoc(v);ans.append((u+x0-x,w+y0-y,round(sc,6)))
 print(p,ans)
# Native illustration displacement, fixed bounding region from earlier independent measurement.
boxes=[]
for p in [53,55]:
 y,x=np.where(im[p][2592:3276,576:1848]<100);boxes.append((x.min()+576,y.min()+2592,x.max()+577,y.max()+2593))
delta=np.subtract(boxes[1][:2],boxes[0][:2]);print('Cicada boxes',boxes,'delta',delta.tolist())
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:
 d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos']);good=set(map(tuple,json.load(z.open('cicada5/geom/good_lines.json'))))
d=d[[t in good for t in zip(d.page,d.line)]].copy();d['x']=(d.x0+d.x1)/2;d['y']=(d.y0+d.y1)/2
D={p:d[d.page==p].reset_index(drop=True) for p in range(40,56)}
for p in [53,55]:
 a=D[p];xd=np.concatenate([np.diff(b.x) for _,b in a.groupby('line')]);yd=np.diff(a.groupby('line').y.median());print('p',p,'accepted',len(a),'median horizontal centre gap',np.median(xd),'line centre gaps',yd.round(2).tolist())
# Fixed art shift, compare to no shift and 1-character/1-line controls; actual glyph coordinates not arbitrary grid indices.
# one-to-one assignment, each target can remain unmatched. Only accepted line maps.
a,b=D[53],D[55];u=a[['x','y']].values;v=b[['x','y']].values;aa=a.rune.values;bb=b.rune.values
rng=np.random.default_rng(5355)
groups=[np.flatnonzero(a.line.values==l) for l in a.line.unique()]
shuffles=np.tile(aa,(10000,1))
for g in groups:shuffles[:,g]=np.take_along_axis(shuffles[:,g],np.argsort(rng.random((10000,len(g))),axis=1),axis=1)
print('Rune alignment: tol, shift, pair count, exact, *14, *27, null means and upper p')
for tol in [20,40,60]:
 for shift in [(0,0),tuple(delta),tuple(-delta),(66,0),(0,67),(0,188),(0,-188),(66,188)]:
  dist=cdist(v,u+shift);cost=np.c_[np.where(dist<=tol,dist,1e6),np.full((len(v),len(v)),tol+1)];i,j=linear_sum_assignment(cost);k=j<len(u);i,j=i[k],j[k];
  actual=np.array([sum(bb[i]==aa[j]*m%29) for m in [1,14,27]])
  null=np.stack([(bb[i]==shuffles[:,j]*m%29).sum(1) for m in [1,14,27]],1)
  print(tol,shift,len(i),actual.tolist(),null.mean(0).round(3).tolist(),((1+(null>=actual).sum(0))/10001).round(4).tolist())
