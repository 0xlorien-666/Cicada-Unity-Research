import zipfile,json,numpy as np,sympy as sp
from PIL import Image
from io import BytesIO
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ps=np.array(list(sp.primerange(2,200000))); gp=ps[:29]; d={int(n.split('/')[-2][:3]):(n,json.loads(z.read(n))) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i][1]['pages'] for c in p['text'] if c in a])
c=np.ones((29,29));
for i in [2,4,6]:
 s=seq(i);np.add.at(c,(s[:-1],s[1:]),1)
log=np.log(c/c.sum(1,keepdims=True)); rng=np.random.default_rng(421)
def score(s):return log[s[..., :-1],s[...,1:]].mean(-1)
# measured reference points from earlier page 7 geometry register; use normalized coordinates, not claimed glyph coordinates
xy=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])/np.array([2400,3600]); print('reference points',xy)
for i in range(7,18):
 s=seq(i);n=len(s);t=np.arange(n);lens=[]; selectors=[]; coords=[]
 # extract actual image ink centroid for each horizontal band; associate bands with transcription lines by rank, not individual glyph segmentation
 for p in d[i][1]['pages']:
  im=np.asarray(Image.open(BytesIO(z.read(d[i][0].rsplit('/',1)[0]+'/'+p['filename']))).convert('L').resize((480,720)))
  lines=[sum(ch in a for ch in l) for l in p['text'].splitlines()];lines=[l for l in lines if l]; lens.append(sum(lines))
  # image-coordinate proxy: horizontal bands in central 80% of page, actual dark ink centroid per band
  edges=np.linspace(72,648,len(lines)+1).astype(int)
  for l,y0,y1 in zip(lines,edges[:-1],edges[1:]):
   yy,xx=np.where(im[y0:y1,48:432]<100); x=(xx.mean()+48)/480 if len(xx) else .5; y=(yy.mean()+y0)/720 if len(yy) else (y0+y1)/1440
   coords.extend([(x,y)]*l)
 coords=np.array(coords); assert len(coords)==n
 for reflect in [False,True]:
  q=xy.copy();q[:,1]=1-q[:,1] if reflect else q[:,1]
  nearest=((coords[:,None,:]-q[None,:,:])**2).sum(2).argmin(1)
  selectors.extend([(f'nearest parity reflection={reflect}',nearest%2),(f'nearest x reflection={reflect}',(q[nearest,0]>.5).astype(int))])
 selectors.extend([('ink centroid x', (coords[:,0]>.5).astype(int)),('ink centroid y',(coords[:,1]>.5).astype(int))])
 K=[]; L=[]
 for name,b in selectors:
  for u,v in [(13,17),(174,464),(29,41),(17,41),(13,82)]:
   for flip in [0,1]:
    b2=b^flip
    for local in [False,True]:
     j=np.where(b2,np.cumsum(b2)-1,np.cumsum(1-b2)-1) if local else t
     for sign in [-1,1]:
      K.append(sign*(ps[np.where(b2,v-1,u-1)+j]-1)%29);L.append((name,u,v,flip,local,sign))
 K,ix=np.unique(K,axis=0,return_index=True);L=[L[j] for j in ix];sc=score((K+s)%29);j=sc.argmax(); hits=0
 for _ in range(99):
  x=s.copy();off=0
  for l in lens:
   ids=np.arange(off,off+l);ids=ids[s[ids]!=0];x[ids]=rng.permutation(s[ids]);off+=l
  hits+=score((K+x)%29).max()>=sc[j]
 print('geometry',i,len(K),score(s),sc[j],L[j],hits,'/99','selector counts',[(name,int(b.sum())) for name,b in selectors])
# recursion graph, spectral support exact modulo29 for periods dividing 28
from collections import Counter
cycles={}
for seed in range(29):
 x=seed;path=[]
 while x not in path:path.append(x);x=int((ps[x]-1)%29)
 cyc=path[path.index(x):]; canonical=min(tuple(cyc[j:]+cyc[:j]) for j in range(len(cyc))); cycles.setdefault(canonical,[]).append(seed)
print('cycles',cycles)
for cyc,seeds in cycles.items():
 N=len(cyc); print('cycle',cyc,'basin',len(seeds),'fft magnitudes',np.round(abs(np.fft.fft(cyc)),4))
 if 28%N==0:
  w=pow(2,28//N,29); print('NTT', [sum(v*pow(w,j*k,29) for j,v in enumerate(cyc))%29 for k in range(N)])
# independent checksum: metadata versus actual page57 boundaries
s=seq(17); heading=sum(ch in a for ch in d[17][1]['pages'][0]['text'].split('>')[0]); body=gp[s[heading:]]; pref=np.r_[0,np.cumsum(body)]; print('parable',len(s),heading,gp[s[:heading]].sum(),body.sum())
from itertools import permutations
for vals in permutations([1031,1229,1259]):
 targets=np.cumsum(vals); cuts=[np.flatnonzero(pref==v).tolist() for v in targets];
 if all(cuts):print('exact checksum ordering',vals,cuts)
# artwork numbers tested only as literal totals at page/section level; no arbitrary modulo
for i in range(7,16):
 s=seq(i); print('section totals',i,len(s),int(gp[s].sum()),[(p['number'],int(sum(gp[a.index(ch)] for ch in p['text'] if ch in a))) for p in d[i][1]['pages']])
