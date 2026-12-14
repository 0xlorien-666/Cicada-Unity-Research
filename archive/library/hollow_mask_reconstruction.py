import numpy as np
from collections import Counter
# Published canonical byte stream, Campaign VII with 3 Round 34 corrections.
h='cbe7a7ba61ed7eb75cf99cdef704b7d479ca0f2166893b576dc6ad1996428d857372c5273650850550541c49e651c74cfd10153b56ab9c50fe7692456ac47c337aff19c0c749a96ca44fcdb172902e528e3ac9c1ad1c6f41d3dcc631ec543823de96482253e520ce7a3f1fda0eb82073498fc5f736ab23b82aed56360d14a3c1c9b35678a98d48ab0a81e90df52ea0987dd25cadf6ae99bde7210e7034fbf9f8e9d9c0526912faf8f0e4fe369475d112eb83a6af9028a751809c135126c0aa21009b9f59b073692f6e4ad144c24c7f1539af063d4696fb548edb943b3a343397443449f9900075af6aeac479ee2081ad908d2ad61638e0c0719eace6b424bd50'
b=np.array(list(bytes.fromhex(h))); b[[45,50,246]]=[0x6b,0x2f,0xc6];assert len(b)==256
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
p54='ᚪᛗᛝᛞᛡᚦᛉᛁᛗᛡᛞᛈᛝᚢᚹᚪᛗᛏᚪᛝᛝᚦᛡᚹᛋᚻᛁᚳᚫᛈᚫᚷᚩᛗᛁᚪᛖᚩᛏᚹᚩᚠᚣᚢᛏᛄᚦᛄᛠᛖᚳᚾᛠᚳᛠᛖᚱᚩᚢᛉᛞᚹᚻᛒᛝᚠᚪᚳᛄᚢᚩᛄᛡᛠᛁᛚᚷᚻᛒᚢᛄᛉᚪᚳᚹᛡᛗᚩᛈᚣᛞᛡᛚᛈᛇᛁᚦᚱᚣᚷᛗᛉᛟᚷᛋᛗᛈᛄᛟᛞᛟᛏᛡᛟᛏᛝᛁᛗᛝᚣᚪᚫᛝᚱᚣᛄᚾᛚᚢᛉᛒᚻᛈᛄᚩᛠᚷᚫᚹᛉᛋᛞᚳᚢᛏᛟᚻᛇᚾᛈᛏᛠᚣᛒᚢᚷᚷᚪᛇᚾᚷᚩᛖᛚᛗᛒᚦᚣᛡᛟᛇᚣᛗᚳᛟᚦᛖᛚᚱᛇᛈᚱᛞᚣᛉᛞᛝᚣᛈᛋᛖᛉᚹᚳᚷᚠᛞᚱᛖᛞᛖᚹᚩᛇᛟᚻᚩᛟᛒᛋᚻᛠᚪᚳᛁᛗᛉᛄᛗᛖᛗᛚᚷᚩᛏᚦᛉᛖᛠᚱᚷᚣ'
p55='ᛝᚫᛗᛁᚹᛋᛒᛉᛗᛋᛇᚷᛞᚦᚫᚠᛡᚪᛒᚳᚢᚹᚱᛒᛠᚠᛉᛁᛗᚢᚳᛈᚻᛝᛚᛇᛗᛋᛞᛡᛈᚠᛒᚻᛇᚳᛇᛖᛠᛖᛁᚷᛉᚷᛋᛖᛋᛇᚦᚦᛖᛋᚦᛟᚳᛠᛁᛗᚳᛉᛞᛄᚢᛒᛖᛁ'
r=np.array([A.index(x) for x in p54+p55]);assert len(r)==308
z=r.reshape(14,22)[3:-3,3:-3].copy(); print('rune lengths',len(p54),len(p55),'core zeros',np.count_nonzero(z==0))
def rank(a,p):
 a=np.array(a,dtype=np.int64)%p; n=0
 for j in range(a.shape[1]):
  ix=np.flatnonzero(a[n:,j]);
  if not len(ix):continue
  i=n+ix[0];a[[n,i]]=a[[i,n]];a[n]=a[n]*pow(int(a[n,j]),-1,p)%p
  a=(a-a[:,j,None]*a[n][None,:]* (np.arange(len(a))!=n)[:,None])%p;n+=1
  if n==len(a):break
 return n
G=b.reshape(16,16); U,V=G[:8],G[8:];print('grid ranks mod29',rank(G,29),rank(U,29),rank(V,29));print('grid bitplane ranks GF2',[rank(G>>k,2) for k in range(8)])
# Direct affine combination of corresponding grid halves -> Hollow; fit first four rows, verify last four. All D2 flips of core and grid independently; select by training hits.
coef=np.array([(a,c) for a in range(29) for c in range(29)]); best=[]
for layout,g in [('16x16',G),('interleaved',b.reshape(16,16).reshape(8,2,16).transpose(1,0,2).reshape(16,16)),('printed left/right',b.reshape(32,8).reshape(2,16,8).transpose(0,2,1).reshape(16,16))]:
 for flip in range(4):
  zz=z[::(-1 if flip&1 else 1),::(-1 if flip&2 else 1)].ravel();u,v=g.reshape(2,128)%29
  pred=(coef[:,0,None]*u+coef[:,1,None]*v)%29; delta=(zz-pred)%29
  scores=np.array([(delta[:,:64]==k).sum(1) for k in range(29)]);i,j=np.unravel_index(scores.argmax(),scores.shape);best.append((int(scores[i,j]),int((delta[j,64:]==i).sum()),layout,flip,tuple(coef[j]),int(i)))
print('best affine train/holdout',sorted(best,reverse=True));
# Bit erasure cardinalities: each of the ten choices of two missing bits.
from itertools import combinations
for x,y in combinations(range(5),2):
 m=31^(1<<x)^(1<<y); c=Counter(i&m for i in range(29));print('missing bits',x,y,'completion counts',sorted(c.values()),'unique patterns',sum(v==1 for v in c.values()))
# Check whether 8x16 core is a low rank block itself and whether adjoining numerical halves adds independent rows
print('core rank',rank(z,29),'joined ranks',rank(np.vstack([U,z]),29),rank(np.vstack([V,z]),29));print('grid row/column totals mod29',G.sum(1)%29,G.sum(0)%29)
# Test literal complementary folds of the printed 32x8 rectangle, without fitted constants.
P=b.reshape(32,8)
pairs=[('top/bottom',P[:16],P[16:]),('top/bottom mirrored',P[:16],P[16:][::-1]),('left/right',P[:,:4],P[:,4:]),('left/right mirrored',P[:,:4],P[:,4:][:,::-1]),('alternating rows',P[::2],P[1::2]),('alternating columns',P[:,::2],P[:,1::2])]
from scipy.stats import binom
print('literal folds: matches out of 128, max over four core orientations and five operations')
for name,u,v in pairs:
 u,v=u.ravel(),v.ravel(); candidates=[u%29,v%29,(u+v)%29,(u-v)%29,(u^v)%29];hits=[]
 for k,arr in enumerate(candidates):
  for f in range(4):
   zz=z[::(-1 if f&1 else 1),::(-1 if f&2 else 1)].ravel();hits.append((int((zz==arr).sum()),k,f))
 print(name,max(hits),'unique modulo128',len(set(u%128)),len(set(v%128)))
# Exact F-free rectangular peel control across all factor pairs of 308 with 128-core after three layers
print('factor layouts with area128 after 3 layers',[(i,308//i) for i in range(7,309) if 308%i==0 and (i-6)*(308//i-6)==128]);
print('F addresses',np.flatnonzero(r==0).tolist()); print('128 core 13/64 multiplier matches',np.count_nonzero(z.ravel()[64:]==27*z.ravel()[:64]%29)); print('reverse core same relation',np.count_nonzero(z.ravel()[::-1][64:]==27*z.ravel()[::-1][:64]%29))
rng=np.random.default_rng(128);N=3000; hits=np.zeros(2,dtype=int)
for _ in range(N):
 q=np.array([rng.permutation(row) for row in z]); rr=[rank(np.vstack([u,q]),29) for u in [U,V]];hits[0]+=rr[1]<16;hits[1]+=min(rr)<16
print('row inventory shuffle lower half rank deficiency / either',hits,N)
# Show the 13 pairs as exact addresses in reverse order.
w=z.ravel()[::-1];print('matched addresses (reverse core)',np.flatnonzero(w[64:]==27*w[:64]%29).tolist());print('matched pairs',[(int(w[i]),int(w[i+64])) for i in np.flatnonzero(w[64:]==27*w[:64]%29)])
