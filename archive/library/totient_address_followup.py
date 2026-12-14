from pathlib import Path
import numpy as np, math
from sympy import reduced_totient, totient, n_order
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
rng=np.random.default_rng(10333301)
pages={p['number']:seq(p['text']) for s in range(7,18) for p in D[s]['pages']}
a=np.r_[pages[6][82:],pages[7][:194]]; h=np.r_[pages[54],pages[55]]; q=pages[32]; assert len(a)==len(h)==308 and len(q)==121
print('Arithmetic: N, phi, lambda, multiplicative orders of 1033,3301,503,509,383,479')
ks=[1033,3301,503,509,383,479]
for n in [29,60,121,308,729,1145,1729,299,8671]:
 print(n,totient(n),reduced_totient(n),[int(n_order(k,n)) if math.gcd(k,n)==1 else None for k in ks])
# Test the exact CRT factor-isolation on both 308 streams. No offset search, two natural origins.
p=np.arange(308); refl=p.reshape(14,22)[:,::-1].ravel(); mult=[1033%308,3301%308,197,503%308,509%308,383%308,479%308]
print('multipliers',mult)
# Compare transformed Spirals against Hollow; original reflection fixed as baseline; both direct and composed.
Y=[];names=[]
for o in [0,1]:
 for k in mult:
  ix=(o+k*(p-o))%308
  for mode,ind in [('direct',ix),('reflection then map',refl[ix]),('map then reflection',ix[refl])]:
   Y.append(a[ind]); names.append((o,k,mode))
Y=np.array(Y); M=Y==h; hits=M.sum(1); tr=M[:,:232].sum(1); te=M[:,232:].sum(1); w=tr.argmax(); b=hits.argmax(); print('cross models',len(Y),'best full',names[b],hits[b],'best train',names[w],tr[w],te[w]);print('197 cases',[(names[j],int(hits[j]),int(tr[j]),int(te[j])) for j in range(len(Y)) if names[j][1]==197]);
# Preserve contiguous rune order within each page through independent circular rotation.
B=20000; null=[];hold=[]
for _ in range(B//200):
 z=np.c_[h[(np.arange(232)+rng.integers(232,size=(200,1)))%232],h[232+(np.arange(76)+rng.integers(76,size=(200,1)))%76]]
 m=z[:,None,:]==Y; null.extend(m.sum(-1).max(1)); v=m[:,:,:232].sum(-1).argmax(1);hold.extend(m[np.arange(200),v,232:].sum(-1))
print('cross family p', (1+np.sum(np.array(null)>=hits[b]))/(B+1),'holdout p',(1+np.sum(np.array(hold)>=te[w]))/(B+1),'holdout mean',np.mean(hold))
# Do the established reflection matches concentrate at unit addresses? conditional on 23 matches and preserve ring/page totals.
G=p.reshape(14,22); ring=np.minimum.reduce([p//22,13-p//22,p%22,21-p%22]); match=a[refl]==h
U=np.array([[math.gcd(int(i-o),308)==1 for i in p] for o in [0,1]])
print('reflection matches',match.sum(),'units count',U.sum(1),'unit matches',U@match.astype(int))
Z=np.tile(match,(B,1))
for r in range(7):
 for pag in [p<232,p>=232]:
  ids=np.flatnonzero((ring==r)&pag);Z[:,ids]=rng.permuted(Z[:,ids],axis=1)
v=Z.astype(int)@U.T; obs=U@match.astype(int); mu=v.mean(0);sd=v.std(0); print('unit match expected',mu,'family two-sided p',(1+np.sum((np.abs((v-mu)/sd)).max(1)>=np.abs((obs-mu)/sd).max()))/(B+1))
# Main-diagonal pairing on page32: 55 off-diagonal pairs. Keep first row/column exactly fixed; thus preserve 563/569 checksums.
R,C=np.triu_indices(11,1); L=R*11+C; Rt=C*11+R; gpq=gp[q]; print('p32 row, col, diag sum',gpq[:11].sum(),gpq[::11].sum(),gpq[::12].sum())
print('p32 paired prime complement families',[(int(v),int(110-v)) for v in gp if v<55 and 110-v in gp])
def stats(z):
 g=gp[z];return np.stack([(g[...,L]+g[...,Rt]==110).sum(-1),(z[...,L]==z[...,Rt]).sum(-1)],axis=-1)
ob=stats(q); z=np.tile(q,(B,1)); ids=np.flatnonzero((np.arange(121)//11>0)&(np.arange(121)%11>0));z[:,ids]=rng.permuted(z[:,ids],axis=1); ns=stats(z); print('p32 pair counts',ob,'mean',ns.mean(0),'upper tails',(1+(ns>=ob).sum(0))/(B+1));print('p32 prime complements positions',[(int(x+1),int(y+1),int(gpq[x]),int(gpq[y])) for x,y in zip(L,Rt) if gpq[x]+gpq[y]==110]); print('p32 first row/col complement pairs',int(np.sum(gpq[L[R==0]]+gpq[Rt[R==0]]==110)))
