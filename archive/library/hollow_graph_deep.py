import numpy as np, io, zipfile, csv, json
from pathlib import Path
from PIL import Image
import cv2
from scipy.ndimage import label,binary_fill_holes
from skimage.morphology import skeletonize
from collections import Counter
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
# topology, no rune data used in selection
with zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip') as Z:
 a=np.asarray(Image.open(io.BytesIO(Z.read('page_55.jpg'))).convert('L'))[1440:2480,680:1740]
print('TREE TOPOLOGY: threshold, closing, ink components>=30px, enclosed regions>=30px, region sizes, Euler characteristic (unfiltered)')
for t in (200,210,220,230,240):
 for k in (1,5,9):
  mask=cv2.morphologyEx((a<t).astype('uint8'),cv2.MORPH_CLOSE,np.ones((k,k),np.uint8)).astype(bool)
  lab,n=label(mask,np.ones((3,3)));counts=np.bincount(lab.ravel())[1:]; holes=binary_fill_holes(mask)&~mask;lh,nh=label(holes); hs=np.bincount(lh.ravel())[1:];print(t,k,int(sum(counts>=30)),int(sum(hs>=30)),sorted(map(int,hs[hs>=1000]),reverse=True),n-nh)
# graph of fixed relation and chain statistics
w=z.ravel()[::-1];u,v=w[:64],w[64:];hit=v==27*u%29;cycle=np.array([pow(27,i,29) for i in range(28)]); lg=np.full(29,-1);lg[cycle]=np.arange(28);e=lg[u[hit]];m=np.isin(cycle,u[hit]);print('matched cycle edges',sorted(e.tolist()),'distinct',len(set(e)))
def chain(m):
 n=len(m);return max([sum(1 for j in range(n) if all(m[(i+k)%n] for k in range(j+1))) for i in range(n)])
print('longest consecutive edge chain',chain(m));print('edge adjacency',sum(m&np.roll(m,1)))
# All-page comparator on reliably aligned rune records. Only take full contiguous accepted line runs, no crossing gaps.
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as Z:
 good=set(map(tuple,json.loads(Z.read('cicada5/geom/good_lines.json')))); rows=list(csv.DictReader(io.StringIO(Z.read('cicada5/geom/glyph_map.csv').decode())))
lines={}
for arow in rows:
 p,l,i,x=map(int,[arow['page'],arow['line'],arow['pos'],arow['rune']]);
 if (p,l) in good:lines.setdefault((p,l),[]).append((i,x))
blocks=[]
for p in range(54):
 run=[];last=-2
 for (pp,l),vline in sorted(lines.items()):
  if pp!=p:continue
  if l!=last+1 and run:blocks.append((p,last, np.array(run)));run=[]
  run.extend(x for _,x in sorted(vline));last=l
 if run:blocks.append((p,last,np.array(run)))
# Compare every contiguous 128-run window, and every 14x22 window's peeled core, as available in accepted blocks. Both directions; fixed multiplier.
res=[]; count=0; count_free=0
for p,l,seq in blocks:
 for start in range(len(seq)-127):
  q=seq[start:start+128];count+=1;count_free+=int(not np.any(q==0));
  h=max(int(np.sum(q[64:]==27*q[:64]%29)),int(np.sum(q[:64]==27*q[64:]%29)));res.append((h,p,l,start,int(np.sum(q==0))))
print('control contiguous windows',count,'F-free',count_free,'best',sorted(res,reverse=True)[:12], '>=13',sum(v[0]>=13 for v in res)); print('blocks lengths >=128',[(p,l,len(q)) for p,l,q in blocks if len(q)>=128]);print('eligible 308 runs',sum(max(0,len(q)-307) for _,_,q in blocks))
# Max statistic over all 28 nonzero multipliers and either direction, for the fixed core only.
params=np.arange(1,29); obs=(v[None,:]==params[:,None]*u%29).sum(1);print('core multiplier histogram',obs.tolist(),'max',int(obs.max()),'argmax',params[obs==obs.max()].tolist())
rng=np.random.default_rng(554128);N=200000; tail=0; fixed=0; maxima=Counter(); means=[]
for _ in range(N//1000):
 q=rng.permuted(np.tile(v,(1000,1)),axis=1);sc=(q[:,None,:]==(params[:,None]*u%29)[None,:,:]).sum(2); mx=sc.max(1);tail+=int(sum(mx>=13));fixed+=int(sum(sc[:,26]>=13));maxima.update(mx.tolist())
print('fixed pair inventory shuffle, max multiplier >=13',tail,N,'fixed -2',fixed,'hist',sorted(maxima.items()))
# Cross-validation: fit multiplier on first / second halves, verify other half; family selection repeated on shuffled controls.
def cv(q):
 h=q[:,None,:]==(params[:,None]*u%29)[None,:,:];s1=h[:,:,:32].sum(2);s2=h[:,:,32:].sum(2);i=s1.argmax(1);j=s2.argmax(1); ix=np.arange(len(q));return s1[ix,i],s2[ix,i],s2[ix,j],s1[ix,j],i,j
print('split observed train test train test multipliers',tuple(x.tolist() for x in cv(v[None])))
# check selected fixed relation split by rows and source page
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1];print('hits first/second32',int(hit[:32].sum()),int(hit[32:].sum()),'crosspage',int(hit[:7].sum()),'samepage',int(hit[7:].sum()))
# Direct extrapolation of the reverse-core relation to the physical grid: source row y+4 -> target row y, same col.
Q=r.reshape(14,22);idx=np.arange(308).reshape(14,22); upper=Q[:-4];lower=Q[4:]; aidx=idx[:-4];bidx=idx[4:]; corepair=np.isin(aidx,ids)&np.isin(bidx,ids); h=upper==27*lower%29;print('extend vertical -4: core pairs',int(h[corepair].sum()),int(corepair.sum()),'external pairs',int(h[~corepair].sum()),int((~corepair).sum()));print('external nonzero pairs',int((h&~corepair&(lower!=0)&(upper!=0)).sum()),int((~corepair&(lower!=0)&(upper!=0)).sum()))
print('hits by source target row:',[(i,i+4,int(h[i].sum()),int(corepair[i].sum()),int((h[i]&~corepair[i]).sum())) for i in range(10)])
# Edge shells: preserve the exact core positions, independently permute outside core within each source page, including fixed F.
outside=np.setdiff1d(np.arange(308),ids);groups=[outside[(outside<232)&(r[outside]!=0)],outside[(outside>=232)&(r[outside]!=0)]]
obsout=int(h[~corepair].sum());tail=0;null=[]
for _ in range(100):
 q=np.tile(r,(1000,1))
 for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
 h0=(q[:,aidx.ravel()]==27*q[:,bidx.ravel()]%29)[:,~corepair.ravel()].sum(1);null.extend(h0.tolist())
print('exterior fixed core and page inventories/F control',obsout,'mean',np.mean(null),'tail',int(sum(np.array(null)>=obsout)),len(null))
# Local distribution of vertical offsets, all nonzero products for full page; no new fitting in extension.
print('fixed -2 full-grid offsets',[(d,int((Q[:-d]==27*Q[d:]%29).sum()),int(Q[:-d].size)) for d in range(1,14)])
# tree hole counts with meaningful component scale, excluding isolated tiny raster artefacts
print('large enclosed regions count thresholds 1000, 2000, 5000')
for t in (200,210,220,230,240):
 mask=cv2.morphologyEx((a<t).astype('uint8'),cv2.MORPH_CLOSE,np.ones((5,5),np.uint8)).astype(bool); holes=binary_fill_holes(mask)&~mask; lh,nh=label(holes);hs=np.bincount(lh.ravel())[1:];print(t,[int(sum(hs>=n)) for n in (1000,2000,5000)])
# plot evidence only: exact relation across full 14x22 matrix, and crop with large closed regions overlay
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
fig,ax=plt.subplots(1,2,figsize=(12,5));m=np.zeros((14,22));m[:10]=1;m[:10][corepair]=2;m[:10][h&~corepair]=3;m[:10][h&corepair]=4
ax[0].imshow(m,cmap=ListedColormap(['#eeeeee','#dce4ec','#b6d7e8','#cc9966','#206a73']),vmin=0,vmax=4); ax[0].set_title('Fixed rule: target = −2 × value four rows below\nTeal: 13 core matches; orange: outside matches');ax[0].set_xticks(range(0,22,3));ax[0].set_yticks(range(14));ax[0].set_xlabel('Column (zero-based)');ax[0].set_ylabel('Target row (zero-based)');
mask=cv2.morphologyEx((a<220).astype('uint8'),cv2.MORPH_CLOSE,np.ones((5,5),np.uint8)).astype(bool);lh,nh=label(binary_fill_holes(mask)&~mask);hs=np.bincount(lh.ravel());big=np.flatnonzero(hs>=1000);big=big[big!=0]; ax[1].imshow(a,cmap='gray',vmin=0,vmax=255);overlay=np.ma.masked_where(~np.isin(lh,big),lh);ax[1].imshow(overlay,cmap='viridis',alpha=.65);ax[1].set_title('Page 55 outline\nLarge enclosed regions, threshold 220');ax[1].axis('off');fig.tight_layout();fig.savefig(R/'hollow_graph_evidence.png',dpi=150)
