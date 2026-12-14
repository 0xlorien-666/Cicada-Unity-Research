from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
from collections import Counter
from math import prod
q=H[232:];q=q[q!=20].reshape(3,5,5)
# Additive logs encode exact product; compare modular products to a small frozen set of established moduli.
mods=[29,109,919,1033,1729,3301]
a=np.arange(25).reshape(5,5);outer=a[(np.minimum.reduce(np.indices((5,5)).tolist()+[(4-np.indices((5,5))[0]),(4-np.indices((5,5))[1])])==0)] if False else np.array([i for i in range(25) if min(i//5,i%5,4-i//5,4-i%5)==0]);inner=np.array([i for i in range(25) if min(i//5,i%5,4-i//5,4-i%5)==1]);center=np.array([12]);
for name,ix in [('outer',outer),('inner',inner),('center',center)]:
 v=gp[q.reshape(3,25)[:,ix]].ravel(); n=prod(map(int,v));print('square',name,len(v),'log product',np.log(v).sum(),'mod products',[n%m for m in mods],'factor counts',sorted(Counter(v).items()))
for k,r in enumerate(rings):
 v=gp[H[r][~np.isin(H[r],E)]];n=prod(map(int,v));print('Hollow filtered ring',k+1,'n',len(v),'log product',np.log(v).sum(),'mod products',[n%m for m in mods])
# Spatial spectral test: transform prime numbers into log prime (Riemann gas energy), compare with index and raw prime. Fixed square arrangement and Hollow interior, max non-DC normalized Fourier power, and fixed lag 64 interior correlation. Null preserves exact region inventory and F locations.
R=np.random.default_rng(1729); B=20000
regions=[('three squares',q.ravel(),(3,5,5)),('Hollow interior',H[G[3:-3,3:-3].ravel()],(8,16))]
for name,x,shape in regions:
 groups=[]
 if name=='three squares':
  for j in range(3):
   for ix in [outer,inner,center]:
    ids=ix+25*j;groups.append(ids[x[ids]!=0])
 else:
  ids=G[3:-3,3:-3].ravel()
  for pg in [ids<232,ids>=232]:
   for r in rings[3:]:
    j=np.flatnonzero(pg & np.isin(ids,r) & (x!=0));groups.append(j)
 z=np.tile(x,(B+1,1))
 for g in groups:
  if len(g)>1:z[1:,g]=R.permuted(z[1:,g],axis=1)
 out=[]
 for lab,weights in [('index',np.arange(29)),('prime',gp),('logprime',np.log(gp))]:
  v=weights[z].reshape((-1,)+shape);axes=tuple(range(1,v.ndim));v=v-v.mean(axis=axes,keepdims=True);f=abs(np.fft.fftn(v,axes=axes))**2;f=f.reshape(len(z),-1); f/=f.sum(1,keepdims=True);s=f.max(1);peak=np.unravel_index(f[0].argmax(),shape); print(name,lab,'peak',peak,'power',s[0],'tail',int((s[1:]>=s[0]).sum()),B);out.append(s)
  if name=='Hollow interior':
   w=v.reshape(len(z),-1); t=(w[:,:64]*w[:,64:]).sum(1)/np.sqrt((w[:,:64]**2).sum(1)*(w[:,64:]**2).sum(1)); print(' lag64 corr',t[0], 'two sided tail',int((abs(t[1:])>=abs(t[0])).sum()),B)
 # selected family max standardized using first 5000 nulls
 o=np.stack(out,1); mu=o[1:5001].mean(0);sd=o[1:5001].std(0); zz=(o-mu)/sd;print('family peak adjusted',int((zz[5001:].max(1)>=zz[0].max()).sum()),B-5000)
