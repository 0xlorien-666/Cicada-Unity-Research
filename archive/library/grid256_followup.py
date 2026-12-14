from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
import hashlib
from scipy.stats import chisquare
T={p['number']:t for i in range(7,18) for p,t,r in page_arrays(i)}
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
rows=[]; alpha='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
for k in (49,50,51):
 rr=[l.split() for l in T[k].splitlines() if re.fullmatch(r'(?:[0-4][0-9A-Za-z]\s+){7}[0-4][0-9A-Za-z]\s*',l)];rows+=rr;print('page',k,'rows',len(rr),'runes',len(P[k]))
q=np.array([[int(x[0]) for x in r] for r in rows]);r=np.array([[alpha.index(x[1]) for x in row] for row in rows]);v=q*60+r;b=v.astype('uint8').ravel();print('base tests',[(base,int((q*base+r).max()),bool(r.max()<base)) for base in range(58,63)])
print('byte count',len(b),'minmax',b.min(),b.max(),'distinct',len(set(b)),'sha256',hashlib.sha256(b.tobytes()).hexdigest());print('page sums',v[:10].sum(),v[10:23].sum(),v[23:].sum());print('row sums',v.sum(1).tolist());print('col sums',v.sum(0).tolist());print('digit high',np.bincount(q.ravel()).tolist(),'low',np.bincount(r.ravel(),minlength=60).tolist());print('missing lows',[(i,alpha[i]) for i in range(60) if i not in r]);print('missing f chance', (252/256)**256);print('byte entropy',-sum((c/256)*math.log2(c/256) for c in collections.Counter(b).values()));print('byte residue29',np.bincount(b%29,minlength=29).tolist());print('byte sums/prime counts',v.sum(),sp.factorint(int(v.sum())),sp.primepi(int(v.sum())))
# preregistered reflection stats for natural layout and 16x16; exact equal bytes and bit similarity, low/high digits; modular sums rows and columns
rng=np.random.default_rng(20261209)
def stats(b):
 out=[]
 for shape in [(32,8),(16,16)]:
  x=b.reshape(shape)
  for y in (x[::-1],x[:,::-1],x[::-1,::-1]):
   out.extend([np.sum(x==y)//2, np.unpackbits((x^y).astype('uint8')).sum()/2])
  out.extend([np.sum(x.sum(0)%29==0),np.sum(x.sum(1)%29==0)])
 return np.array(out)
obs=stats(b); null=np.array([stats(rng.permutation(b)) for _ in range(9999)]);print('stats',obs.tolist(),'means',null.mean(0).tolist(),'upper',(null>=obs).sum(0).tolist(),'lower',(null<=obs).sum(0).tolist());
# GF2 rank of raster and 8 bitplanes
bits=np.unpackbits(b).reshape(32,64)
def rank2(m):
 m=m.copy().astype(np.uint8);rank=0
 for c in range(m.shape[1]):
  p=np.flatnonzero(m[rank:,c]);
  if not len(p):continue
  p=p[0]+rank;m[[p,rank]]=m[[rank,p]];mask=m[:,c].astype(bool);mask[rank]=False;m[mask]^=m[rank];rank+=1
  if rank==m.shape[0]:break
 return rank
print('binary rank 32x64',rank2(bits),'64x32',rank2(bits.reshape(64,32)),'bitplane ranks',[rank2(bits[:,k::8]) for k in range(8)],'ones per bit',bits.reshape(-1,8).sum(0).tolist());
# Fixed lookup map test: byte parity and page orientations, output a repeating key of length 256; train on earlier half of Spiral branches, test latter. Score conditional association relative to unigram trained on solved text.
counts=np.ones((29,29));uc=np.ones(29)
for i in solved:
 p=decode(i);np.add.at(counts,(p[:-1],p[1:]),1);np.add.at(uc,p,1)
log=np.log(counts/counts.sum(1,keepdims=True))-np.log(uc/uc.sum())[None,:]
C=raw(15); h=len(C)//2
# 32 candidate base streams x both signs, all phases; no score-based selection on holdout
# row and col byte order, reversals and separate high/low/prime-count channels
lookup=np.array([int(sp.primepi(k)) for k in range(256)])
def keys(b):
 ks=[]
 for m in (b.reshape(32,8),b.reshape(16,16)):
  for w in (m.ravel(),m.T.ravel()):
   for u in (w,w[::-1]):
    for v in (u,u//60,u%60,lookup[u]):ks.append(v.astype(int)%29)
 return np.unique(np.array(ks),axis=0)
def experiment(b):
 K=keys(b);k=np.concatenate([K,-K]);idx=(np.arange(len(C))[None,:]+np.arange(256)[:,None])%256
 # compute on train only, use fixed phase and sign in test
 train=idx[:,:h]; best=(-np.inf,None,None)
 for j,row in enumerate(k):
  x=(C[:h]+row[train])%29; sc=log[x[:,:-1],x[:,1:]].mean(1);i=int(sc.argmax());
  if sc[i]>best[0]:best=(sc[i],j,i)
 _,j,i=best;x=(C[h:]+k[j,idx[i,h:]])%29;return float(log[x[:-1],x[1:]].mean()),best,len(k)*256
# modest controls; actual expensive so 39
score,fit,n=experiment(b); print('grid key fixed holdout',score,fit,n,'raw',log[C[h:-1],C[h+1:]].mean(),flush=True)
# use fixed chosen model on permutations only, not comparable to full selection; instead 19 full searches
hits=0
for i in range(19):hits+=experiment(rng.permutation(b))[0]>=score
print('full model shuffle control',hits,19)
