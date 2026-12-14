from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# Polynomial formal series A=1+sum(c[n] z^n), n starts at 1.
# L=zA'/A: L_n=n c_n - sum_{k=1}^{n-1} L_k c_{n-k}.
def transform(v, inverse=False):
 v=np.asarray(v,dtype=np.int64);N=v.shape[-1];assert N<29
 out=np.zeros_like(v)
 for i in range(N):
  if inverse:
   cross=np.sum(v[...,:i]*out[...,:i][...,::-1],axis=-1)
   out[...,i]=(v[...,i]+cross)*pow(i+1,-1,29)%29
  else:
   cross=np.sum(out[...,:i]*v[...,:i][...,::-1],axis=-1)
   out[...,i]=((i+1)*v[...,i]-cross)%29
 return out
rng=np.random.default_rng(1961229)
for n in range(1,29):
 q=rng.integers(0,29,(10,n));assert np.array_equal(q,transform(transform(q),True))
print('Roundtrip: 280 vectors, lengths 1–28, all exact')
# choose eight variants: forward/inverse, forward/reversed orientation, raw/offset by one.
params=[(inv,rev,offset) for inv in [False,True] for rev in [False,True] for offset in [0,1]]
def models(v):
 return np.stack([(transform((v[...,::-1] if rev else v)+off,inv)-off)[...,::(-1 if rev else 1)]%29 for inv,rev,off in params],axis=-2)
# Use independently solved texts to build language model. Leave section out for solved tests.
B=199
for i in range(18):
 counts=np.ones((29,29));
 for h in solved:
  if h==i:continue
  s=decode(h);np.add.at(counts,(s[:-1],s[1:]),1)
 log=np.log(counts/counts.sum(1,keepdims=True))
 def score(q):return log[q[...,:-1],q[...,1:]].sum(-1)
 # Raw ciphertext, plus decoded plaintext separately for reference.
 for plain in ([False,True] if i in solved else [False]):
  groups={}
  for p,t,r in page_arrays(i,plain):
   for line in t.splitlines():
    q=seq(line)
    if 2<=len(q)<29:groups.setdefault(len(q),[]).append(q)
  if not groups:continue
  rawscore=0;obs=np.zeros(len(params));null=np.zeros((B,len(params)));nlines=0;npairs=0
  for n,rows in groups.items():
   v=np.array(rows); nlines+=len(v);npairs+=len(v)*(n-1);rawscore+=score(v).sum();obs+=score(models(v)).sum(0)
   w=np.broadcast_to(v,(B,*v.shape)); idx=rng.random(w.shape).argsort(-1);w=np.take_along_axis(w,idx,-1)
   # compare improvement relative to raw rather than absolute score.
   null+=score(models(w)).sum(1)-score(w).sum(1)[:,None]
  j=obs.argmax();hits=(null.max(1)>=obs[j]-rawscore).sum();print('section',i,'plain',plain,'lines',nlines,'raw',round(rawscore/npairs,5),'best',round(obs[j]/npairs,5),'model',params[j],'null',hits,'/',B)
# Page 13 focus and the known checksum. Check power sums of rune values are permutation invariant.
p,t,r=list(page_arrays(9))[5];q=r[45:68];assert gp[q].sum()==1229
counts=np.ones((29,29))
for h in solved:
 s=decode(h);np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True));s=lambda x:log[x[...,:-1],x[...,1:]].mean(-1)
y=models(q);print('focus raw',s(q),'model scores',s(y).tolist(),'sums',gp[y].sum(-1).tolist());print('focus checksum preserved',sum(gp[y].sum(-1)==1229),'of',len(params))
# Measured geometry: use actual page-13 artwork on the right. Skeletonize the isolated margin.
from skimage.morphology import skeletonize
from scipy.ndimage import convolve
im=Image.open(BytesIO(z.read(d[9][0].rsplit('/',1)[0]+'/13.jpg'))).convert('L').resize((650,975));v=np.array(im);crop=v[160:800,493:640];sk=skeletonize(crop<100);deg=convolve(sk.astype(int),np.ones((3,3),int),mode='constant')-sk
ends=np.argwhere(sk&(deg==1));print('artwork raw skeleton endpoints',len(ends),'top/bottom relative to page midpoint',sum(ends[:,0]+160<487.5),sum(ends[:,0]+160>=487.5));print('endpoint coordinates',[(int(x+493),int(y+160)) for y,x in ends]);
# Plot overlay with exact measured raw endpoints, explicitly not clean terminal branch counts.
from PIL import ImageDraw
out=im.convert('RGB');draw=ImageDraw.Draw(out)
for y,x in ends:
 x+=493;y+=160;draw.ellipse((x-3,y-3,x+3,y+3),outline='red',width=1)
draw.line((493,487,640,487),fill='blue',width=1);out.crop((490,150,645,810)).save(Path(__file__).with_name('branches13_skeleton.jpg'))
