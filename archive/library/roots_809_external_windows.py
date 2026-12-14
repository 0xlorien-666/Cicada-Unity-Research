import numpy as np, math
exec(open('/mnt/data/roots_stirling_template.py').read().split('# Canonical CRT')[0])
# Use both exact section boundaries and every possible page-start or page-end anchored window outside Roots.
# Split manuscript at Roots so no window overlaps the discovery section.
ss=[(i,[seq(p['text']) for p in pages(i)]) for i in range(7,16)]
print('section sizes',[(i,sum(map(len,p))) for i,p in ss])
regions=[(k,[(i,j,a) for i,p in ss if (i<9 if k==0 else i>9) for j,a in enumerate(p)]) for k in [0,1]]
n=np.arange(N);D=(1+809*(n-1))%N; mask=n!=D
G=np.array([g for g in range(2,N) if math.gcd(g,N)==1 and g<=pow(g,-1,N)])
DD=(1+G[:,None]*(n-1))%N; M=DD!=n; selfinv=np.array([pow(int(g),2,N)==1 for g in G]); k809=int(np.where(G==809)[0][0]); rng=np.random.default_rng(191729)
# exact page-preserving null probabilities for window slices

def stats(v,pg):
 v=v.astype(int);pg=np.unique(pg,return_inverse=True)[1]
 f=np.stack([np.bincount(v[pg==i],minlength=29) for i in np.unique(pg)]).astype(float); f[:,0]=0;m=f.sum(1);p=np.divide(f,m[:,None],out=np.zeros_like(f),where=m[:,None]!=0); E=p@p.T
 for i in range(len(m)): E[i,i]=(f[i]*(f[i]-1)).sum()/(m[i]*(m[i]-1)) if m[i]>1 else 0
 valid=M&(v[None,:]!=0)&(v[DD]!=0); ex=(E[pg[None,:],pg[DD]]*valid).sum(1); o=((v[None,:]==v[DD])&valid).sum(1); z=(o-ex)/np.sqrt(ex*(1+selfinv));return int(o[k809]),float(ex[k809]),float(z[k809]),int(1+sum(z>z[k809])),float(z.max()),int(G[z.argmax()])
print('Roots observed',stats(R,np.repeat(np.arange(len(P)),[len(p) for p in P])))
allstats=[]
for reg,items in regions:
 v=np.concatenate([a for i,j,a in items]); pg=np.repeat(np.arange(len(items)),[len(a) for i,j,a in items]); bd=np.r_[0,np.cumsum([len(a) for i,j,a in items])]; starts=sorted(set(int(b) for b in bd if b+N<=len(v))|set(int(b-N) for b in bd if b>=N));
 for start in starts:
  pp=pg[start:start+N]; t=stats(v[start:start+N],pp-pp.min());allstats.append((reg,start,items[int(pp[0])][:2],start-int(bd[pp[0]]),t))
print('window count',len(allstats));print('top 809 windows',sorted(allstats,key=lambda x:-x[-1][2])[:10]); print('top any slope windows',sorted(allstats,key=lambda x:-x[-1][4])[:10]); print('809 >=Roots standardized',sum(x[-1][2]>=4.231 for x in allstats))
# exact conditional comparison of all reversible slopes on fixed Roots origin using circular page rotations, preserving adjacency and F placement by rotating non-F sequence.
pg=np.repeat(np.arange(len(P)),[len(p) for p in P]);ids=[];off=0
for p in P:ids.append(np.flatnonzero(p!=0)+off);off+=len(p)
f=np.stack([np.bincount(p,minlength=29) for p in P]);f[:,0]=0;m=f.sum(1);p=f/m[:,None];E=p@p.T
for i in range(len(P)):E[i,i]=(f[i]*(f[i]-1)).sum()/(m[i]*(m[i]-1))
valid=M&(R[None,:]!=0)&(R[DD]!=0);ex=(E[pg[None,:],pg[DD]]*valid).sum(1);scale=np.sqrt(ex*(1+selfinv));o=((R[None,:]==R[DD])&valid).sum(1);z=(o-ex)/scale;B=2000;tail=np.zeros(2,int)
for _ in range(B):
 r=R.copy()
 for j in ids:r[j]=np.roll(r[j],rng.integers(len(j)))
 sc=(((r[None,:]==r[DD])&valid).sum(1)-ex)/scale;tail += [sc[k809]>=z[k809],sc.max()>=z[k809]]
print('circular page rotation null fixed, any slope',tail.tolist(),B)
