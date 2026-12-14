import numpy as np, sympy as s
from math import comb
from scipy.stats import binomtest
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0])
a=np.array([A.index(c) for c in p54+p55 if c in A]); gp=np.array(list(s.primerange(2,110))); ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1]; z=a[ids]; cycle=np.array([pow(27,k,29) for k in range(28)]); lg=np.full(29,-1);lg[cycle]=np.arange(28);e=lg[z]; d=(e[64:]-e[:64])%28; hit=d==1; x=np.arange(64); I=x[hit]; print('match indices',I,'one-based',I+1);print('upper indices',z[:64][hit],'lower',z[64:][hit]);print('upper GP',gp[z[:64][hit]],'lower GP',gp[z[64:][hit]]);print('upper exponent',e[:64][hit]); print('match mask', ''.join(map(str,hit.astype(int))),np.packbits(hit).tobytes().hex());print('sum positions',I.sum(),(I+1).sum(),'GP sums',gp[z[:64][hit]].sum(),gp[z[64:][hit]].sum(),'exponent sums',e[:64][hit].sum(),e[64:][hit].sum());print('by row',hit.reshape(4,16).sum(1),'col',hit.reshape(4,16).sum(0));
# Test address clustering and geometry conditional on weight 13. Family includes all 63 parity masks, all 6 cube directions, all rectangles' row/col marginals on 4x16 and 8x8, 7 header directions reduced to six bits.
P=np.array([[(-1)**((int(i)&int(j)).bit_count()) for j in x] for i in range(1,64)],dtype=np.int16)
E=np.array([x[x<(x^k)] for k in [1,2,4,8,16,32]]);J=E^np.array([1,2,4,8,16,32])[:,None]
head=gp[z[:7]]%64; H=np.array([x[x<(x^k)] for k in head]); HJ=H^head[:,None]
def stats(q):
 q=q.astype(np.int16); parity=np.abs(q@P.T).max(1); edges=(q[:,E]*q[:,J]).sum((1,2)); hedges=(q[:,H]*q[:,HJ]).sum((1,2)); r=q.reshape(-1,4,16);b=q.reshape(-1,8,8); return np.column_stack([parity,edges,hedges,(r.sum(1)**2).sum(1),(r.sum(2)**2).sum(1),(b.sum(1)**2).sum(1),(b.sum(2)**2).sum(1)])
obs=stats(hit[None])[0];rng=np.random.default_rng(64);n=100000;out=[]
for _ in range(n//1000):
 q=np.argsort(rng.random((1000,64)),axis=1)[:,:13]; m=np.zeros((1000,64),bool);np.put_along_axis(m,q,True,axis=1);out.append(stats(m))
out=np.concatenate(out);mu=out[:20000].mean(0);sd=out[:20000].std(0);zz=(obs-mu)/sd;null=(out[20000:]-mu)/sd;print('mask metrics parity, cube edges, header edges, col4x16,row4x16,col8x8,row8x8',obs,'tail counts',(out[20000:]>=obs).sum(0),'of',len(null),'global',(null.max(1)>=zz.max()).sum());print('parity peak masks',np.flatnonzero(np.abs(P@hit.astype(int))==obs[0])+1,'signed values',(P@hit.astype(int))[np.abs(P@hit.astype(int))==obs[0]])
# Exact hash mask comparison, 8 64-bit blocks, both bit directions, and inversion (not useful to identify content). Conditional on weight.
hashhex='36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'; hb=np.unpackbits(np.frombuffer(bytes.fromhex(hashhex),dtype=np.uint8)).reshape(8,64);hb=np.concatenate([hb,hb[:,::-1],1-hb,1-hb[:,::-1]]).astype(np.int16)
def hashscore(m):return (64-np.abs(m[:,None,:].astype(np.int16)-hb[None]).sum(2)).max(1)
o=hashscore(hit[None])[0];tail=0
for _ in range(100):
 q=np.argsort(rng.random((1000,64)),axis=1)[:,:13];m=np.zeros((1000,64),bool);np.put_along_axis(m,q,True,axis=1);tail+=(hashscore(m)>=o).sum()
print('hash mask best',o,'tail',tail,100000)
# Compare observed identities against original alphabet chance. Conditional on fixed match count, check whether matched rune types have unexpectedly high diversity or sum. Weighted sampling without replacement on actual upper half excluding selection effect.
print('distinct matches',len(set(z[:64][hit])),'of13')
# More importantly, fit predictive simple affine relation on the 51 residual pairs. Previous constant/coset tested. Here train each of two disjoint halves of pair-address bit5 to select affine map (m,b); evaluate other half, compare full method with residual-preserving permutation.
ix=np.flatnonzero(~hit);u=z[:64];l=z[64:]; params=np.array([(m,b) for m in range(1,29) for b in range(29)]);pred=(params[:,0,None]*u+params[:,1,None])%29
# fits with no matching pairs to avoid rediscovering known relation; choose best on training and transfer.
def cv(L):
 M=L[:,None,:]==pred[None];result=np.zeros(len(L),int);chosen=[]
 for v in [0,32]:
  tr=ix[(ix&32)==v];te=ix[(ix&32)!=v];best=M[:,:,tr].sum(2).argmax(1);result+=M[np.arange(len(L)),best][:,te].sum(1);chosen.append(best)
 return result,chosen
ob,ch=cv(l[None]);print('affine residual CV',ob,'models',[params[c[0]].tolist() for c in ch]);tail=0;nn=5000
for _ in range(nn//50):
 L=np.tile(l,(50,1));L[:,ix]=rng.permuted(L[:,ix],axis=1);tail+=(cv(L)[0]>=ob[0]).sum()
print('affine residual CV null',tail,nn)
