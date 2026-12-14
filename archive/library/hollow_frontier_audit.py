from pathlib import Path
import numpy as np,csv,io,zipfile,json
from itertools import product
from scipy.ndimage import label,binary_fill_holes
from scipy.optimize import linear_sum_assignment
from PIL import Image
import cv2
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
a,c=z.ravel()[::-1].reshape(2,64);hit=c==27*a%29;res=(c+2*a)%29
print('core hits',hit.sum())
# Enumerate projective transformations, normalizing first nonzero entry.
M=[]
for i in range(4):
 for tail in product(range(29),repeat=3-i):
  q=(0,)*i+(1,)+tail
  if (q[0]*q[3]-q[1]*q[2])%29:M.append(q)
M=np.array(M);assert len(M)==24360
inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)])
den=(M[:,2,None]*a+M[:,3,None])%29;num=(M[:,0,None]*a+M[:,1,None])%29
pred=np.where(den==0,29,num*inv[den]%29);g=pred==c
print('PGL',len(M),'max all',g.sum(1).max(),'matrix',M[g.sum(1).argmax()].tolist())
non=np.flatnonzero(~hit);tr=non[non%2==0];te=non[non%2==1];s=g[:,tr].sum(1);w=s.argmax();print('PGL nonhit train/test size',len(tr),len(te),'score',s[w],g[w,te].sum(),'ties',sum(s==s[w]),'test tie range',g[s==s[w]][:,te].sum(1).min(),g[s==s[w]][:,te].sum(1).max(),'matrix',M[w].tolist())
rng=np.random.default_rng(330129);null=[]
while len(null)<500:
 y=rng.permuted(np.tile(c[non],(256,1)),axis=1);y=y[np.all(y!=27*a[non]%29,axis=1)]
 for v in y:
  q=c.copy();q[non]=v;gg=pred==q;ss=gg[:,tr].sum(1);j=ss.argmax();null.append((ss[j],gg[j,te].sum()))
  if len(null)==500:break
null=np.array(null);print('PGL null train/test means',null.mean(0),'tails',sum(null[:,0]>=s[w]),sum(null[:,1]>=g[w,te].sum()),len(null))
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as Z:
 good=set(map(tuple,json.loads(Z.read('cicada5/geom/good_lines.json'))));rows=list(csv.DictReader(io.StringIO(Z.read('cicada5/geom/glyph_map.csv').decode())))
lines={}
for item in rows:
 p,l,i,x=map(int,[item['page'],item['line'],item['pos'],item['rune']]);
 if p<54 and (p,l) in good:lines.setdefault((p,l),[]).append((i,x))
blocks=[]
for p in range(54):
 seq=[];last=-2;start=None
 for (pp,l),v in sorted(lines.items()):
  if pp!=p:continue
  if l!=last+1 and seq:blocks.append((p,start,np.array(seq)));seq=[]
  if not seq:start=l
  seq.extend(x for _,x in sorted(v));last=l
 if seq:blocks.append((p,start,np.array(seq)))
W=[];desc=[]
for p,l,q in blocks:
 for i in range(len(q)-63):W.append(q[i:i+64]);desc.append((p,l,i))
W=np.array(W);print('cross section windows',len(W),'pages',len(set(d[0] for d in desc)))
W2=np.vstack([W,W[:,::-1]]); mult=[1,28,27,14]
# Efficient per-row histogram on training residual; ties settled by fixed traversal order.
N=len(W2);rows0=np.arange(N)[:,None]*29
def best(t):
 out=(-1,)
 for m in mult:
  d=(t[None,:]-m*W2)%29
  cnt=np.bincount((d[:,:32]+rows0).ravel(),minlength=N*29).reshape(N,29);i,k=np.unravel_index(cnt.argmax(),cnt.shape)
  if cnt[i,k]>out[0]:out=(int(cnt[i,k]),int((d[i,32:]==k).sum()),m,int(k),int(i))
 return out
for name,t in [('A',a),('B',c),('residual',res)]:
 s2=best(t);i=s2[4];print('cross',name,s2[:4],desc[i%len(W)],'reverse',i>=len(W))
s2=best(res);n2=np.array([best(rng.permutation(res))[:2] for _ in range(100)]);print('cross residual null mean train/test',n2.mean(0),'tails',sum(n2[:,0]>=s2[0]),sum(n2[:,1]>=s2[1]),len(n2))
# Compare region boundaries after thresholding the original scan, no rune information used.
with zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip') as Z:
 im=np.asarray(Image.open(io.BytesIO(Z.read('page_55.jpg'))).convert('L'))[1440:2480,680:1740]
regs=[]
for t in [200,210,220,230,240]:
 ink=cv2.morphologyEx((im<t).astype('uint8'),cv2.MORPH_CLOSE,np.ones((5,5),np.uint8)).astype(bool);lab,n=label(binary_fill_holes(ink)&~ink);cnt=np.bincount(lab.ravel());ids=np.flatnonzero(cnt>=1000);ids=ids[ids!=0];regs.append([lab==i for i in ids]);print('art threshold',t,'regions',len(ids))
base=regs[2];stable=np.ones(len(base),bool)
for t,cur in zip([200,210,220,230,240],regs):
 iou=np.array([[np.count_nonzero(x&y)/np.count_nonzero(x|y) for y in cur] for x in base]);i,j=linear_sum_assignment(-iou);scores=np.zeros(len(base));scores[i]=iou[i,j];stable&=scores>=.5;print('art matched reference',t,'IoU>=.5',sum(scores>=.5),'IoU>=.8',sum(scores>=.8))
print('stable regions',stable.sum(),'of',len(base))
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1];pairs=list(zip(ids[:64][hit],ids[64:][hit]));print('core graph vertices',len(set(v for pair in pairs for v in pair)),'edges',len(pairs),'free dimensions',128-len(pairs))
