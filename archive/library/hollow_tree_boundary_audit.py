import numpy as np, cv2, io,zipfile
from PIL import Image
from scipy.ndimage import binary_fill_holes
from scipy.stats import hypergeom
from pathlib import Path
# Read original archived transcription and numerical data, without running its exploratory tests.
exec(Path('/mnt/data/hollow_mask_reconstruction.py').read_text().split('def rank')[0])
w=z.ravel()[::-1]; u,v=w[:64].reshape(8,8),w[64:].reshape(8,8); hit=(v==27*u%29).ravel()
print('core matches',np.flatnonzero(hit).tolist());assert hit.sum()==13
Z=zipfile.ZipFile('/mnt/data/cicada_work/LP2_pages_40_to_57.zip');a=np.array(Image.open(io.BytesIO(Z.read('page_55.jpg'))).convert('L'))[1440:2480,680:1740]
# Source crop and morphology from previous artwork audit. Thresholds selected without rune data.
def d4(q):
 for k in range(4):
  y=np.rot90(q,k);yield f'rot{k*90}',y;yield f'rot{k*90} flip',y[:,::-1]
 masks=[]
labels=[]; masks=[]; densities=[]
for t in [210,225,240]:
 y,x=np.where(a<t); q=a[y.min():y.max()+1,x.min():x.max()+1]<t
 f=binary_fill_holes(cv2.morphologyEx(q.astype('uint8'),cv2.MORPH_CLOSE,np.ones((9,9),np.uint8))>0)
 for name,im in [('outline',q),('filled',f)]:
  dens=cv2.resize(im.astype('float32'),(8,8),interpolation=cv2.INTER_AREA)
  for lab,d in d4(dens):
   m=np.zeros(64,dtype=np.int16);m[np.argsort(-d.ravel(),kind='stable')[:13]]=1
   masks.append(m);labels.append((t,name,lab));densities.append(d)
M=np.array(masks);sc=M@hit.astype('int16');j=int(sc.argmax());fixed=labels.index((225,'filled','rot0'))
print('tree masks fixed',labels[fixed],sc[fixed], 'best',labels[j],sc[j], 'unique masks',len(np.unique(M,axis=0)))
print('fixed exact tail',hypergeom.sf(sc[fixed]-1,64,13,13),'best unadjusted',hypergeom.sf(sc[j]-1,64,13,13))
rng=np.random.default_rng(55064);N=100000; nullmax=[]
for _ in range(N//1000):
 ix=np.argsort(rng.random((1000,64)),axis=1)[:,:13];q=np.zeros((1000,64),np.int16);np.put_along_axis(q,ix,1,axis=1);nullmax.extend((q@M.T).max(1))
print('mask family null tail',sum(np.array(nullmax)>=sc[j]),N,'mean max',np.mean(nullmax))
# Two separate coordinate components as finite differences: test integrability by zero curl.
# Forward edge convention: horizontal u[y,x], vertical v[y,x].
# curl = u[y,x]+v[y,x+1]-u[y+1,x]-v[y,x].
def curl(u,v):return (u[:-1,:-1]+v[:-1,1:]-u[1:,:-1]-v[:-1,:-1])%29
print('fixed curl zero',np.count_nonzero(curl(u,v)==0),'of49')
# Keep one shared orientation, signs, swap; all family selection replicated in controls.
def curlscore(u,v):
 return max(np.count_nonzero(curl(a,s*b)==0) for (_,x),(_,y) in zip(d4(u),d4(v)) for a,b in [(x,y),(y,x)] for s in [1,-1])
obs=curlscore(u,v);tail=0;NN=3000
for _ in range(NN):tail+=curlscore(u,rng.permutation(v.ravel()).reshape(8,8))>=obs
print('curl family max',obs,'tail',tail,NN)
# Boundary condition: harmonic extension mod29 from actual surrounding ring, test exact predictions.
def solve(A,b,p=29):
 A=np.c_[A.copy()%p,b.copy()%p];n,m=A.shape[0],A.shape[1]-1;row=0; piv=[]
 for col in range(m):
  ii=np.flatnonzero(A[row:,col]);
  if not len(ii):continue
  i=row+ii[0];A[[row,i]]=A[[i,row]];A[row]=A[row]*pow(int(A[row,col]),-1,p)%p
  f=A[:,col].copy();f[row]=0;A=(A-f[:,None]*A[row])%p;piv.append(col);row+=1
  if row==n:break
 if np.any(A[row:,-1]):return row,None
 x=np.zeros(m,dtype=int);x[piv]=A[:row,-1];return row,x
# Laplace equation 4*x - neighbors = 0. Outer ring known. Each cell one equation.
R=r.reshape(14,22); gp=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]);
for peel in [1,2,3,4,5,6]:
 H,W=14-2*peel,22-2*peel; A=np.eye(H*W,dtype=int)*4; rhs=np.zeros(H*W,dtype=int)
 for y in range(H):
  for x in range(W):
   i=y*W+x
   for dy,dx in [(0,1),(0,-1),(1,0),(-1,0)]:
    yy,xx=y+dy,x+dx
    if 0<=yy<H and 0<=xx<W:A[i,yy*W+xx]=-1
 for name,Q in [('index',R),('GP',gp[R]%29)]:
  rhs[:]=0
  for y in range(H):
   for x in range(W):
    for dy,dx in [(0,1),(0,-1),(1,0),(-1,0)]:
     yy,xx=y+dy,x+dx
     if not(0<=yy<H and 0<=xx<W):rhs[y*W+x]+=Q[peel+yy,peel+xx]
  actual=Q[peel:-peel,peel:-peel].ravel();rank,pred=solve(A,rhs);print('harmonic',peel,H,W,name,'rank',rank,'zero residual',int(np.count_nonzero((A@actual-rhs)%29==0)),'match',None if pred is None or rank!=H*W else int(np.count_nonzero(pred==actual)))
# save transparent comparison of fixed and best masks with actual matches.
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,3,figsize=(10,4));
for ax,title,arr in zip(axs,['Actual 13 pair matches','Predefined filled tree mask','Best of 48 tree masks'],[hit,M[fixed],M[j]]):
 ax.imshow(arr.reshape(8,8),cmap='Greens',vmin=0,vmax=1);ax.set_title(title,fontsize=10);ax.set_xticks(range(8));ax.set_yticks(range(8));ax.grid(color='white',linewidth=.5)
fig.tight_layout();fig.savefig('/mnt/data/hollow_tree_mask_test.png',dpi=160);plt.close(fig)
