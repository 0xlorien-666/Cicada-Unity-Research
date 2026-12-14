"""Tests of physical-coordinate overlays. p7/23 dot positions inferred from archive, p56 freshly measured.
Uses only accepted glyph-map rows; never treats missing glyphs as addresses.
"""
import io,zipfile,json,hashlib,itertools
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from scipy.ndimage import label,find_objects,center_of_mass
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from sympy import primerange
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).parent
with zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip') as z:
 im=Image.open(io.BytesIO(z.read('page_56.jpg'))).convert('L');assert im.size==(2400,3600)
 lab,_=label(np.asarray(im)<100); dots=[]
 for i,sl in enumerate(find_objects(lab),1):
  h,w=[s.stop-s.start for s in sl]
  if 25<h<80 and 25<w<80 and abs(h-w)<8:
   a=lab[sl]==i
   if a.sum()>.7*h*w*.785:
    cy,cx=center_of_mass(a);dots.append((cx+sl[1].start,cy+sl[0].start))
P=np.array(dots);assert len(P)==5
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:
 d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos']);good=set(map(tuple,json.load(z.open('cicada5/geom/good_lines.json'))))
D={p:d[(d.page==p)&[ (a,b) in good for a,b in zip(d.page,d.line)]].reset_index(drop=True) for p in [7,23,56]}
xy=lambda q: np.c_[(q.x0+q.x1)/2,(q.y0+q.y1)/2]
X={p:xy(q) for p,q in D.items()};c=D[56].rune.to_numpy();alpha='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';assert hashlib.sha256(''.join(alpha[i] for i in c).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
# Both p7 and p23 inferred: do not claim original scans remeasured.
h,v,delta=2400.6268,3674.0184,419.3576
Q={56:P,7:P*[-1,1]+[h,delta]};Q[23]=Q[7]*[1,-1]+[0,v]
print('TEXT RELATIVE ARTWORK (accepted glyphs only)')
for p in [7,23,56]:
 a=D[p]; g=Q[p];bottom=a.y1.max();top=a.y0.min();side='below' if g[:,1].mean()>(bottom+top)/2 else 'above';gap=g[:,1].min()-bottom if side=='below' else top-g[:,1].max();print(p,'accepted',len(a),'text top/bottom',top,bottom,'dots y range',g[:,1].min().round(2),g[:,1].max().round(2),'side',side,'gap to nearest text edge',round(gap,2))
# Known key indexed by true page56 glyph address, excluding known F pause.
k=np.full(85,-1,int);k[np.arange(85)!=56]=(np.array(list(primerange(2,1000)))[:84]-1)%29
GP=np.array(list(primerange(2,110)))
# Model: source glyphs reflected into target, with independently defined alignment.
# Dot registration, page-centre registration, text-box-centre registration.
def transforms(p):
 s=np.array([-1,1] if p==7 else [-1,-1]);Y=X[p]*s
 return {'dot':Y+P.mean(0)-(Q[p]*s).mean(0),'page centre':Y+np.array([1200,1800])*(1-s),'text centre':Y+X[56].mean(0)-Y.mean(0)}
# Use assignment with a per-glyph dummy so unmatched pairs never force long-distance matches.
def pairing(Y,tol):
 dist=cdist(X[56],Y);cost=np.c_[np.where(dist<=tol,dist,1e6),np.full((len(c),len(c)),tol+1)];i,j=linear_sum_assignment(cost);valid=j<len(Y);return i[valid],j[valid],dist[i[valid],j[valid]]
# Score actual source rune as key, its GP residue or its totient residue. Select sign and offset only on first 42 active positions; hold rest out.
# Source-rune shuffles by accepted line preserve line composition and positions.
def fit(src,i,j):
 active=k[i]>=0;i=i[active];j=j[active];train=i<42;test=i>=42
 if train.sum()==0 or test.sum()==0:return None
 vals=np.stack([src[j],GP[src[j]]%29,(GP[src[j]]-1)%29]);vals=np.r_[vals,-vals]%29
 diff=(k[i][None,:]-vals)%29
 counts=np.stack([(diff[:,train]==a).sum(1) for a in range(29)],axis=1);m,b=np.unravel_index(counts.argmax(),counts.shape)
 return int(counts[m,b]),int((diff[m,test]==b).sum()),int(train.sum()),int(test.sum()),int(m),int(b)
print('\nREGISTRATION COUNTS: tol, pairs, median distance, trained matches/held matches (train/held pair counts)')
rng=np.random.default_rng(3301);plot_data=[]
for p in [7,23]:
 src=D[p].rune.to_numpy();groups=[np.flatnonzero(D[p].line.to_numpy()==l) for l in D[p].line.unique()]
 for name,Y in transforms(p).items():
  for tol in [20,40,60]:
   i,j,dist=pairing(Y,tol);res=fit(src,i,j);print(p,name,tol,len(i),round(float(np.median(dist)),2) if len(i) else None,res)
   if tol==40:
    plot_data.append((p,name,Y,i,j));
    if res:
     ctrl=[]
     for _ in range(1000):
      shuffled=src.copy()
      for g in groups:shuffled[g]=rng.permutation(shuffled[g])
      ctrl.append(fit(shuffled,i,j)[:2])
     a=np.array(ctrl);print('  null 1000 line shuffles held>=observed',int((a[:,1]>=res[1]).sum()),'train>=observed',int((a[:,0]>=res[0]).sum()))
# Check whether the 10 lines through pairs of dots single out the known F pause.
# Feature fixed before looking: minimum perpendicular distance to any of the 10 infinite lines.
F=np.flatnonzero(c==0);pairs=list(itertools.combinations(range(5),2))
def linedist(q,pts):
 a=np.array([pts[i] for i,j in pairs]);b=np.array([pts[j] for i,j in pairs]);v=b-a;d=q[:,None,:]-a[None,:,:];return abs(d[...,0]*v[:,1]-d[...,1]*v[:,0])/np.linalg.norm(v,axis=1)
ld=linedist(X[56][F],P);print('\nF to dot pair lines (minimum distances in pixels)',[(int(f),round(float(x),3),pairs[int(j)]) for f,x,j in zip(F,ld.min(1),ld.argmin(1))]);print('pause rank (1 nearest)',int(np.argsort(np.argsort(ld.min(1)))[np.flatnonzero(F==56)[0]]+1))
# Geometry visualization from actual glyph locations (no decoded text).
fig,axs=plt.subplots(2,3,figsize=(11,9),layout='constrained')
for ax,(p,name,Y,i,j) in zip(axs.ravel(),plot_data):
 ax.scatter(Y[:,0],Y[:,1],s=6,c='#b26947',alpha=.5,label=f'p{p} transformed');ax.scatter(X[56][:,0],X[56][:,1],s=8,c='#32659b',alpha=.7,label='p56');
 for a,b in zip(i,j):ax.plot([X[56][a,0],Y[b,0]],[X[56][a,1],Y[b,1]],c='#48846c',lw=.6)
 ax.set(xlim=(350,2050),ylim=(3250,0),aspect='equal',title=f'{p} → 56: {name}\n{len(i)} matches within 40 px');ax.tick_params(labelsize=7)
axs[0,0].legend(fontsize=7,loc='lower right');fig.suptitle('Physical glyph registration: three independently specified coordinate frames');fig.savefig(R/'cicada_registration_deep.png',dpi=160)
# Is there complementary coverage when both registered pages are combined?
print('\nCOMPLEMENTARY COVERAGE BY TARGET LINE')
for tol in [20,40,60]:
 maps={p:dict(zip(*pairing(transforms(p)['dot'],tol)[:2])) for p in [7,23]};s,t=map(set,maps.values());print('tolerance',tol,'only p7',len(s-t),'only p23',len(t-s),'both',len(s&t),'neither',85-len(s|t));
 for l in D[56].line.unique():
  a=set(np.flatnonzero(D[56].line.to_numpy()==l));print(' line',l,'size',len(a),'p7',len(a&s),'p23',len(a&t),'both',len(a&s&t),'union',len(a&(s|t)))
# Null for geometric coverage using translations by fixed multiples of observed 188px line spacing, not a significance test.
for p in [7,23]:
 Y=transforms(p)['dot'];print('line spacing displacement control',p,[(n,len(pairing(Y+[0,n*188],40)[0])) for n in range(-4,5)])
# Compare dot offsets with last text edge displacement: exact decomposition, no extra fitting.
print('p7 to p56: difference in last text bottom',int(D[7].y1.max()-D[56].y1.max()),'dot shift',delta,'remaining gap difference',delta-(D[7].y1.max()-D[56].y1.max()))
