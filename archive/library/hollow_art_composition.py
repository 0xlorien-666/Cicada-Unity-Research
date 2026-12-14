from pathlib import Path
import numpy as np, zipfile, io
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.stats import fisher_exact
import textblob
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
# Composition: identify recurring motif, align, subtract, keep common/detail.
with zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip') as zz:
 def im(p):return np.array(Image.open(io.BytesIO(zz.read(f'page_{p}.jpg'))).convert('L'))
 p53im,p55im=im(53),im(55)
 crops=[];boxes=[]
 for im0 in [p53im,p55im]:
  q=im0[2592:3276,576:1848]; ys,xs=np.where(q<100); box=(576+xs.min(),2592+ys.min(),576+xs.max()+1,2592+ys.max()+1);boxes.append(box); x,y,X,Y=box;crops.append(im0[y:Y,x:X])
 x,y=crops; print('cicada image bboxes',boxes,'translation',np.array(boxes[1][:2])-boxes[0][:2]);print('shapes',x.shape,y.shape)
 for t in [64,100,128,160,192,224]:
  u=x<t;v=y<t;intersection=(u&v).sum();union=(u|v).sum();print('threshold',t,'ink counts',u.sum(),v.sum(),'F1',2*intersection/(u.sum()+v.sum()),'IoU',intersection/union,'exclusive',int((u^v).sum()))
 d=x.astype(float)-y.astype(float);print('grayscale exact',np.mean(d==0),'MAE',np.mean(abs(d)),'RMSE',np.mean(d*d)**.5,'correlation',np.corrcoef(x.ravel(),y.ravel())[0,1])
 # Same-sized control shifts around the frozen bounding-box registration.
 u=x<128;v=y<128
 f=[]
 for dx in range(-8,9):
  for dy in range(-8,9):
   vv=np.roll(v,(dy,dx),(0,1));f.append((2*np.sum(u&vv)/(u.sum()+vv.sum()),dx,dy))
 print('best integer shifts',sorted(f,reverse=True)[:3])
 # Visual of common and exclusive ink: dark shared, blue p53 only, orange p55 only.
 out=np.full((*u.shape,3),255,np.uint8);out[u&v]=[30,30,30];out[u&~v]=[37,105,183];out[~u&v]=[205,100,40];Image.fromarray(out).save(R/'hollow_cicada_subtraction.png')
# Data composition: peel three rings, preserve addresses, align two halves.
# Test literal fold vs translation (the existing -2 anomaly requires translation).
X,Y=z[:4],z[4:];print('fold / translation forward multiplier 14:')
for name,yy in [('translate',Y),('horizontal reflection',Y[:,::-1]),('vertical reflection',Y[::-1]),('half turn',Y[::-1,::-1])]:print(name,int(np.sum(yy==14*X%29)),int(np.sum(yy==X)))
# Reversible two-channel decomposition following the same recipe. Preserve original numerical scales.
# Train on rows 0-1 of both aligned halves; test on rows 2-3; do not mix them in the transform.
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  c=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(c)
  if c in mp:out.append(mp[c])
 return np.array(out,int)
counts=np.ones((29,29))*10
f=next(Path(textblob.__file__).parent.rglob('en-spelling.txt'))
for l in f.read_text().splitlines():
 t=l.split()
 if len(t)==2 and t[1].isdigit():
  a=enc(t[0]);np.add.at(counts,(a[:-1],a[1:]),int(t[1]))
log=np.log2(counts/counts.sum(1,keepdims=True)*29)
# Fixed candidate menu, each channel has four rows. Use row-internal adjacency only.
def channels(x,y):
 ans={}
 for label, yy in [('raw alignment',y),('scale alignment',27*y%29)]:
  # For forward order Y=14X => 27Y=X. Average and detail are lossless over F29.
  a=(x+yy)*15%29;d=(x-yy)*15%29
  assert np.array_equal((a+d)%29,x) and np.array_equal((a-d)%29,yy)
  for nm,t in [('common',a),('detail',d)]:
   ans[label+'/'+nm]=t
   # One dimensional Haar splits within each row; recursively separate coarse and detail.
   for level in range(1,4):
    low=(t[...,::2]+t[...,1::2])*15%29;high=(t[...,::2]-t[...,1::2])*15%29
    ans[label+'/'+nm+f'/level{level} detail']=high
    ans[label+'/'+nm+f'/level{level} common']=low
    t=low
 ans['baseline A']=x;ans['baseline B']=y
 return ans

def scores(x,y):
 out=[];names=[]
 for name,q in channels(x,y).items():
  for direction in [1,-1]:
   qq=q[...,::direction];l=log[qq[...,:-1],qq[...,1:]];out.append(np.stack([l[...,:2,:].mean((-2,-1)),l[...,2:,:].mean((-2,-1))],-1));names.append((name,direction))
 return np.stack(out,-2),names
s,names=scores(X,Y);ix=s[:,0].argmax();print('candidate count',len(names),'best train',names[ix],s[ix],'baseline A/B',s[-4:]);print('all candidate scores',list(zip(names,np.round(s,4).tolist())))
# Null: shuffle aligned pairs jointly within rows, exactly preserving pair inventory, scale matches and row inventory.
# Frozen training winner evaluated on withheld rows; compare entire train/select/test procedure in null.
rng=np.random.default_rng(555753);N=10000;dist=[];mx=[]
for _ in range(N//100):
 ixp=np.argsort(rng.random((100,4,16)),axis=-1);xx=np.take_along_axis(np.broadcast_to(X,(100,4,16)),ixp,axis=-1);yy=np.take_along_axis(np.broadcast_to(Y,(100,4,16)),ixp,axis=-1)
 v,_=scores(xx,yy);i=v[:,:,0].argmax(1);dist.extend(v[np.arange(100),i,1]);mx.extend(v[:,:,0].max(1))
print('joint pair shuffle null count',N,'train tail',sum(np.array(mx)>=s[ix,0]),'withheld tail',sum(np.array(dist)>=s[ix,1]),'null withheld mean',np.mean(dist))
# fixed art-derived operation for whole rectangle: fold pairs by central reflection, then common/detail; geometry independently defined.
# preserve full 308, compare plain equality and 14-match along mirror halves against row-preserving controls.
Q=r.reshape(14,22);a=Q[:7];b=Q[7:][::-1];print('full rectangle horizontal fold equality',sum((a==b).ravel()),'14-multiplier',sum((b==14*a%29).ravel()))
# zero locations as erasures, not rune F: remove from detail sequence only (fixed representation).
a=(X+27*Y)*15%29;d=(X-27*Y)*15%29;print('scale matched / detail zeros',sum((d==0).ravel()),'common at holes',a[d==0].tolist())
for k,name in [(a[d==0],'common at holes'),(a[d!=0],'common at nonholes'),(d[d!=0],'nonzero detail')]:
 print(name,len(k),float(log[k[:-1],k[1:]].mean()))
# Restrict search to a minimum 8 adjacent transitions in each train/test half;
# check the 13 extracted common symbols under conditional permutation preserving the 13 holes.
allowed=[i for i,(n,direction) in enumerate(names) if '/level2' not in n and '/level3' not in n]
j=allowed[np.argmax(s[allowed,0])];print('restricted candidate count',len(allowed),'winner',names[j],s[j]);tails=[0,0];extract=[]
rng=np.random.default_rng(20261214)
for _ in range(100):
 p=np.argsort(rng.random((100,4,16)),axis=-1);xx=np.take_along_axis(np.broadcast_to(X,(100,4,16)),p,axis=-1);yy=np.take_along_axis(np.broadcast_to(Y,(100,4,16)),p,axis=-1);ss,_=scores(xx,yy);ii=np.array(allowed)[ss[:,allowed,0].argmax(1)];tails[0]+=int(sum(ss[np.arange(100),ii,0]>=s[j,0]));tails[1]+=int(sum(ss[np.arange(100),ii,1]>=s[j,1]));aa=(xx+27*yy)*15%29;dd=(xx-27*yy)*15%29;hh=aa[dd==0].reshape(100,13);extract.extend(log[hh[:,:-1],hh[:,1:]].mean(1))
print('restricted null tails',tails,N,'hole extraction score',float(log[a[d==0][:-1],a[d==0][1:]].mean()),'hole extraction null tail',int(sum(np.array(extract)>=log[a[d==0][:-1],a[d==0][1:]].mean())),N)
