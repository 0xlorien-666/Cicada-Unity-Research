import numpy as np,zipfile,json,io
from PIL import Image,ImageDraw
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/009_branches/section.json')))); R=[]; page=[]; lines=[]; cols=[]; perms={k:[] for k in ['identity','odd_line_reverse','odd_page_reverse','odd_line_order_reverse','even_line_reverse','all_line_reverse']}
for k,p in enumerate(d['pages']):
 start=len(R); ls=[]
 for l,t in enumerate(p['text'].splitlines()):
  v=[A.index(c) for c in t if c in A]; idx=np.arange(len(R),len(R)+len(v)); ls.append(idx);R+=v;page.extend([k]*len(v));lines.extend([l]*len(v));cols.extend(range(len(v)))
 for name in perms:
  use=ls
  if name=='odd_line_reverse' and k%2 or name=='even_line_reverse' and not k%2 or name=='all_line_reverse':use=[v[::-1] for v in ls]
  if name=='odd_page_reverse' and k%2:use=[v[::-1] for v in ls[::-1]]
  if name=='odd_line_order_reverse' and k%2:use=ls[::-1]
  perms[name].extend(np.concatenate(use))
R=np.array(R);page=np.array(page);lines=np.array(lines);cols=np.array(cols);N=len(R);pos=np.arange(N);D=(1+809*(pos-1))%N; mask=D!=pos;q=(R==R[D])&(R!=0)&mask
print('length',N,'baseline',sum(q),'page lengths',np.bincount(page))
# fixed page-side art crops: native coordinates scaled down for masks; left/right border corresponding via translation or mirror
imgs=[]
for k in range(7):
 n=next(n for n in z.namelist() if n.endswith('/'+str(k+8)+'.jpg'));im=Image.open(io.BytesIO(z.read(n))).convert('L');print('page image',k+8,im.size)
 # crop outer 24% away from text, use whole height, same width; compare direct and mirror
 w,h=im.size; a=np.array(im.crop((0 if k%2==0 else w-int(w*.24),0,int(w*.24) if k%2==0 else w,h)))<100;imgs.append(a)
print('tree mask overlap IoU against p8, direct and reflected')
for i,b in enumerate(imgs):
 print(8+i,round(np.sum(imgs[0]&b)/np.sum(imgs[0]|b),5),round(np.sum(imgs[0]&b[:,::-1])/np.sum(imgs[0]|b[:,::-1]),5))
# predefine relation categories based on art side and printed line positions, no fitted positions
features=np.array([page%2==page[D]%2,page%2!=page[D]%2,page==page[D],lines==lines[D],cols==cols[D],(lines==lines[D])&(cols==cols[D]),np.abs(lines-lines[D])<=1,np.abs(cols-cols[D])<=1])
names=['same side','opposite side','same page','same printed row','same rune column','same row and column','within one row','within one column']
# masks along address orbit: exactly same side vs mixture, inspect all three
tr=np.stack([pos,D,D[D]],1);tr=tr[(tr[:,0]<tr[:,1])&(tr[:,0]<tr[:,2])]; print('all same side cycles',sum(np.all(page[tr]%2==page[tr[:,0],None]%2,axis=1)),'mixed',sum(~np.all(page[tr]%2==page[tr[:,0],None]%2,axis=1)))
P=np.array(list(perms.values()));Dperm=np.array([p[D] for p in P]);X=R[P]; o=((X==R[Dperm])&(X!=0)&mask).sum(1); print('reading orientations',list(zip(perms,o.tolist())))
# shuffle preserves page inventory and F positions, compare same fixed transforms and geometry statistics
rng=np.random.default_rng(8091729); B=10000; f=[];g=[]
for _ in range(B//100):
 x=np.tile(R,(100,1))
 for k in range(7):
  ids=np.flatnonzero((page==k)&(R!=0));x[:,ids]=rng.permuted(x[:,ids],axis=1)
 y=(x==x[:,D])&(x!=0)&mask;f.append(y.astype('int32')@features.T.astype('int32')); xx=x[:,P];g.append(((xx==x[:,Dperm])&(xx!=0)&mask).sum(2))
f=np.concatenate(f);g=np.concatenate(g); actual=features@q.astype('int32');print('geometry: opportunities, observed, null mean, upper tail, conditional match enrichment')
for i,name in enumerate(names):
 print(name,int(sum(features[i]&mask)),int(actual[i]),round(f[:,i].mean(),3),int(sum(f[:,i]>=actual[i])))
print('reading orientation: observed, null mean, tail')
for i,n in enumerate(perms):print(n,int(o[i]),round(g[:,i].mean(),3),int(sum(g[:,i]>=o[i])))
print('max orientation tail',sum(g.max(1)>=o.max()),'/',B)
# compare page pairs p8/11 vs other pages in same tree orientation, direct counts via fixed transform
