import zipfile,io,json,itertools
import numpy as np
from PIL import Image
from scipy.ndimage import label,find_objects,center_of_mass
from scipy.spatial.distance import cdist,jensenshannon
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
p={q['number']:np.array([A.index(c) for c in q['text'] if c in A]) for s in range(7,18) for q in D[s]['pages']}
# Exactly the previous size and roundness detector; extend to LP1 scans.
def dots(n):
 a=np.array(Image.open(io.BytesIO(z.read(n))).convert('RGB').resize((480,720))).min(2)<100
 lab,_=label(a);pts=[]
 for i,sl in enumerate(find_objects(lab)):
  if sl is None:continue
  h=sl[0].stop-sl[0].start;w=sl[1].stop-sl[1].start
  if not (9<=h<=17 and 9<=w<=17 and .8<=w/h<=1.25):continue
  m=lab[sl]==i+1;area=m.sum()
  if 110<=area<=165 and area/(w*h)>.65:
   yy,xx=center_of_mass(m);pts.append((xx+sl[1].start,yy+sl[0].start))
 return np.array(pts).reshape(-1,2)
base=dots(next(n for n in z.namelist() if n.endswith('/7.jpg')));base=base[base[:,1]>480];base-=base.mean(0);assert len(base)==5
signs=np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
for n in z.namelist():
 if '/liber_primus/' not in n or not n.endswith('.jpg') or int(n.split('/')[-2][:3])>=7:continue
 a=dots(n);hits=[]
 for s in signs:
  b=base*s;best=0
  for v in a:
   for w in b:best=max(best,int((cdist(b+(v-w),a).min(1)<=1).sum()))
  hits.append(best)
 print('LP1',n.split('/')[-2:],len(a),hits)
# Physical dots split at section edges: bottom p7, top p23, bottom p56.
print('Blocks')
for lo,hi in [(0,7),(8,22),(23,56),(57,57)]:
 x=np.concatenate([p[i] for i in range(lo,hi+1)]); print(lo,hi,hi-lo+1,len(x),np.count_nonzero(x==0))
# Test whether marker boundaries show a larger change in observable statistics than other section boundaries. Fixed 85 runes per side.
x=np.concatenate([p[i] for i in range(58)]).astype(int); cuts={i:sum(len(p[j]) for j in range(i)) for i in range(1,58)}
starts=[D[s]['pages'][0]['number'] for s in range(8,18)]; markers=[8,23,57]; stats=[]
for i in starts:
 k=cuts[i]; a=x[k-85:k]; b=x[k:k+85]; assert len(a)==len(b)==85
 f=lambda q:np.bincount(q,minlength=29)
 g=lambda q:np.bincount(q[:-1]*29+q[1:],minlength=841)
 vals=[jensenshannon(f(a),f(b),base=2),jensenshannon(g(a),g(b),base=2),abs(np.mean(a==0)-np.mean(b==0))]
 stats.append(vals);print('boundary',i,'marker',i in markers,'JS rune/bigram and F difference',np.round(vals,4))
stats=np.array(stats);ids=[starts.index(i) for i in markers]; obs=stats[ids].mean(0); null=np.array([stats[list(q)].mean(0) for q in itertools.combinations(range(len(starts)),3)]);print('marker means',obs,'all 3 boundary subsets',len(null),'tails',(null>=obs-1e-12).sum(0))
# Global affine maps using previously measured fixed registrations: do not assume translation and reflection commute.
v=3674.0184; h=2400.6268; d=419.3576
print('fourth composition y constants H(V(y))',v-d,'V(H(y))',v+d,'difference',2*d)
