import numpy as np, zipfile,io
from PIL import Image,ImageDraw
from scipy.ndimage import distance_transform_edt
from scipy.optimize import linear_sum_assignment
from itertools import combinations
from collections import Counter
from sympy import primerange
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
pts=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])
# Fit exact conic in centered, scaled coordinates.
u=(pts-pts.mean(0))/400; x,y=u.T
_,_,vt=np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)])
a,b,c,d,e,f=vt[-1]; Q=np.array([[a,b/2],[b/2,c]]); l=np.array([d,e]); center=-np.linalg.solve(Q,l)/2; k=-(center@Q@center+l@center+f); M=Q/k/400**2; ctr=pts.mean(0)+400*center
print('ellipse center',ctr,'axes',1/np.sqrt(np.linalg.eigvalsh(M)))
# Rotate around ellipse center and obtain pair intersections using equal radial forms.
def rot(t):return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
Ms=[rot(t)@M@rot(t).T for t in np.arange(4)*np.pi/4]; points=[]
for i,j in combinations(range(4),2):
 D=Ms[i]-Ms[j]; A=(D[0,0]+D[1,1])/2; B=(D[0,0]-D[1,1])/2; C=D[0,1]; phase=np.arctan2(C,B); delta=np.arccos(np.clip(-A/np.hypot(B,C),-1,1));
 for sign in [-1,1]:
  t=(phase+sign*delta)/2
  for add in [0,np.pi]:
   v=np.array([np.cos(t+add),np.sin(t+add)]);points.append(v/np.sqrt(v@Ms[i]@v))
P=np.array(points);print('intersection count',len(P),'radii',Counter(np.round(np.linalg.norm(P,axis=1),2)))
# Four reflected dot sets including the fourth unshifted and two possible orders when a translation is retained.
R=np.array([2400.6268,3674.0184])-pts
for name,A in [('unshifted',R),('H after V',R-[0,419.3576]),('V after H',R+[0,419.3576])]:print('fourth',name,'bbox',A.min(0),A.max(0))
# Faint central tree crop on page55, fixed crop/threshold, no fitted orientation. Pixel units reduced by 5.
name=next(n for n in z.namelist() if n.endswith('/55.jpg'));im=Image.open(io.BytesIO(z.read(name))).convert('RGB').resize((480,720));a=np.asarray(im); gray=a.mean(2);crop=(125,280,355,500); x0,y0,x1,y1=crop
mask=np.zeros(gray.shape,bool);mask[y0:y1,x0:x1]=gray[y0:y1,x0:x1]<235; yy,xx=np.where(mask); box=np.array([[xx.min(),yy.min()],[xx.max(),yy.max()]]); tc=box.mean(0);print('tree bbox',box,'center',tc,'ink',mask.sum());dt=distance_transform_edt(~mask)
def distances(q):
 ij=np.rint(q).astype(int);return dt[np.clip(ij[:,1],0,719),np.clip(ij[:,0],0,479)]
# fixed mapping: center bounding box, native scale. also radius fit (isotropic) to half shorter bbox side.
for name,A in [('unshifted',R),('H after V',R-[0,419.3576]),('V after H',R+[0,419.3576])]:print('absolute dots near tree',name,distances(A/5).round(1))
patterns={'five fourth':(R-R.mean(0))/5,'24 intersections':P/5}
for name,p in patterns.items():
 for mode in ['native','fit']:
  scale=1 if mode=='native' else min(box[1]-box[0])/2/np.linalg.norm(p,axis=1).max()
  q=p*scale; d=distances(tc+q); arr=np.array([distances(tc+q@rot(t).T) for t in np.linspace(0,2*np.pi,360,endpoint=False)]); print(name,mode,'mean distance',round(d.mean(),3),'hits<=3',sum(d<=3),'rotation controls <= mean',sum(arr.mean(1)<=d.mean()+1e-10),'of 360','best angle',arr.mean(1).argmin())
# Render fixed registration overlay; note native and fit are exploratory.
canvas=Image.new('RGB',(960,720),'white');dr=ImageDraw.Draw(canvas)
for i,(name,p) in enumerate(patterns.items()):
 canvas.paste(im,(i*480,0));q=p+tc
 for x,y in q:dr.ellipse((i*480+x-3,y-3,i*480+x+3,y+3),outline='#cf233f',width=2)
 dr.rectangle((i*480+x0,y0,i*480+x1,y1),outline='#206a88');dr.text((i*480+10,10),name+' | centered, native scale',fill='black')
canvas.save('/mnt/data/tree_ellipse_registration.png')
# Klein action on nonzero indices via negation and inversion; distinct from rotation group C4.
remaining=set(range(1,29));orbits=[]
while remaining:
 x=min(remaining);iv=pow(x,-1,29);o=sorted({x,-x%29,iv,-iv%29});orbits.append(o);remaining-=set(o)
print('Klein orbits',orbits);exc={0}|{x for o in orbits if len(o)<4 for x in o};print('exceptional indices',sorted(exc),'primes',[list(primerange(2,110))[x] for x in sorted(exc)])
# Compare exact group partition with earlier five balanced runes G W N OE AE.
old={6,7,9,22,25};print('earlier balanced indices',sorted(old),'overlap',old&exc)
# Test reflection-equivariant relation in Hollow interior (all 24 pairings of the 4 transforms are not needed; 6 ordered assignments to H,V).
import json
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json'))));h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]);h=h.reshape(14,22)[3:-3,3:-3][::-1,::-1];assert not (h==0).any();op=np.array([np.arange(29),-np.arange(29)%29,[0]+[pow(i,-1,29) for i in range(1,29)],[0]+[-pow(i,-1,29)%29 for i in range(1,29)]])
from itertools import permutations
assign=list(permutations([1,2,3],2));
def scores(h):
 a=h[...,:4,:8];b=h[...,:4,8:][...,::-1];c=h[...,4:,:8][...,::-1,:];d=h[...,4:,8:][...,::-1,::-1];res=[]
 for i,j in assign:
  q=op[i,a]==b;r=op[j,a]==c;s=op[i^j,a]==d;res.append(np.stack([q.sum((-1,-2))+r.sum((-1,-2))+s.sum((-1,-2)),(q&r&s).sum((-1,-2))],axis=-1))
 return np.stack(res,axis=-2)
obs=scores(h);print('V4 assignments neg/inv/neg-inv, total pair matches and complete orbits',list(zip(assign,obs.tolist())))
rng=np.random.default_rng(55);B=20000;v=h.ravel();m=np.tile(v,(B,1));m[:,7:]=rng.permuted(m[:,7:],axis=1);sc=scores(m.reshape(B,8,16));print('V4 family null exceed',np.sum(sc.max(1)>=obs.max(0),axis=0),'of',B)
# Whole-section exact frequency check of exceptional symbols, with exchangeable-label control.
raw=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]);c1=np.bincount(raw[:232],minlength=29);c2=np.bincount(raw[232:],minlength=29);tot=c1+c2; ids=[1,12,17,28];print('Hollow full exceptional counts',[(i,int(c1[i]),int(c2[i]),int(tot[i])) for i in [0]+ids]);print('whole alphabet count',tot.tolist());
from math import comb
num=sum(comb(n,4) for n in Counter(tot[1:]).values());print('all four equal, label null',num,comb(28,4),num/comb(28,4))
# Order positions as reciprocal exception pairs (1,28) and (12,17); symmetry within each pair.
a0,b0,c0,d0=np.array(list(permutations(range(1,29),4))).T
same=(tot[a0]==tot[b0])&(tot[a0]==tot[c0])&(tot[a0]==tot[d0]);paired=(c1[a0]==c1[b0])&(c1[c0]==c1[d0]);different=c1[a0]!=c1[c0];print('equal totals and same counts within each pair on page54, different between pairs',int((same&paired&different).sum()),len(a0),float((same&paired&different).mean()))
print('section counts for the four special indices')
for n in z.namelist():
 if n.endswith('section.json'):
  sec=json.loads(z.read(n));counts=np.bincount([A.index(c) for p in sec['pages'] for c in p['text'] if c in A],minlength=29);print(n.split('/')[-2],counts[ids].tolist())
