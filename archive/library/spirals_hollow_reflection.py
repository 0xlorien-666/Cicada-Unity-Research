from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}
a=np.r_[seq(pages[6])[82:],seq(pages[7])[:194]]; h=seq(text(15)); G=np.arange(308).reshape(14,22); ix=G[:,::-1].ravel(); b=a[ix]; m=b==h
rings=np.minimum.reduce([G//22,13-G//22,G%22,21-G%22]).ravel()
print('F positions original A',np.flatnonzero(a==0)+1,'reflected A',np.flatnonzero(b==0)+1,'H',np.flatnonzero(h==0)+1,'overlap',sum((b==0)&(h==0)))
print('matching positions',np.flatnonzero(m)+1)
print('ring: size, matches, source GP, target GP, source F, target F')
for k in range(7):
 q=rings==k; print(k+1,q.sum(),m[q].sum(),gp[b[q]].sum(),gp[h[q]].sum(),sum(b[q]==0),sum(h[q]==0))
print('row: matches',m.reshape(14,22).sum(1)); print('column: matches',m.reshape(14,22).sum(0)); print('page matches',m[:232].sum(),m[232:].sum()); print('difference histogram',np.bincount((h-b)%29,minlength=29))
# check whether differences repeat along horizontal or vertical adjacency in grid, excluding page boundary not necessary for fixed grid.
e1=G[:,:-1].ravel();e2=G[:,1:].ravel(); e3=G[:-1,:].ravel();e4=G[1:,:].ravel()
# alternate interpretations: same source-target difference nearby, contiguous match runs, ring histogram similarity, paired difference symmetry.
def metrics(b,h):
 d=(h-b)%29; m=d==0
 hh=np.stack([(d[...,e1]==d[...,e2]).sum(-1),(d[...,e3]==d[...,e4]).sum(-1)],-1)
 cc=np.stack([(m[...,e1]&m[...,e2]).sum(-1),(m[...,e3]&m[...,e4]).sum(-1)],-1)
 # absolute differences of rune histograms per ring, smaller means similar
 l=[]
 for k in range(7):
  q=rings==k
  l.append(np.abs((b[...,q,None]==np.arange(29)).sum(-2)-(h[...,q,None]==np.arange(29)).sum(-2)).sum(-1))
 return np.concatenate([m.sum(-1)[...,None],hh,cc,(-np.sum(l,axis=0))[...,None]],-1)
obs=metrics(b,h); print('metrics exact, horizontal equal shift, vertical equal shift, horizontal adjacent matches, vertical adjacent matches, negative ring histogram L1',obs)
# preserve actual sequence of each physical page segment via circular rotations independently. Test all 120 prior models as family, as well as fixed geometry.
Y=[];names=[]
for r,c in [(7,44),(14,22),(22,14),(44,7)]:
 t=np.arange(308).reshape(r,c)
 for f,u in [('id',t),('halfturn',t[::-1,::-1]),('left right',t[:,::-1]),('up down',t[::-1,:]),('transpose',t.T)]:
  for fn,x in [('id',a),('atbash',28-a),('times14',14*a%29),('times27',27*a%29),('shift12',(a+12)%29),('shift24',(a+24)%29)]:Y.append(x[u.ravel()]);names.append((r,c,f,fn))
Y=np.array(Y); rng=np.random.default_rng(3301);B=20000; out=[]; fam=[]; fixed=[]; ring=[]
for _ in range(B//100):
 z=np.concatenate([h[(np.arange(n)[None,:]+rng.integers(n,size=(100,1)))%n+start] for n,start in [(232,0),(76,232)]],axis=1)
 out.append(metrics(np.broadcast_to(b,z.shape),z)); fam.extend((z[:,None,:]==Y[None,:,:]).sum(-1).max(-1));fixed.extend((z==b).sum(1));ring.append(np.stack([(z[:,rings==k]==b[rings==k]).sum(-1) for k in range(7)],1))
out=np.concatenate(out); ring=np.concatenate(ring); print('circular controls B',B,'fixed metrics null means',out.mean(0),'p upper',(1+(out>=obs).sum(0))/(B+1)); print('120 family p',(1+sum(np.array(fam)>=obs[0]))/(B+1),'family mean',np.mean(fam))
# Ring standardized enrichment relative to whole set of rings, selection adjusted.
rr=np.array([m[rings==k].sum() for k in range(7)]); mu=ring.mean(0); sd=ring.std(0); zz=(rr-mu)/sd; print('ring expected',mu,'ring z',zz,'max adjusted p',(1+sum(((ring-mu)/sd).max(1)>=zz.max()))/(B+1))
# Exact relationship for three Fs to target Fs given fixed geometry; compare to circular controls of source and target.
# Count distances to nearest target F in reflected grid, Manhattan distances.
src=np.flatnonzero(b==0); tgt=np.flatnonzero(h==0); dist=lambda p,q:np.abs(p[:,None]//22-q[None,:]//22)+np.abs(p[:,None]%22-q[None,:]%22)
print('F nearest Manhattan distances',dist(src,tgt).min(1))
# Conditional on ring counts and total match count: is clustering along rows surprising?
# Preserves mask count per ring and per physical page, testing only arrangement of matching locations.
obs_adj=int((m[e1]&m[e2]).sum()); obs_tri=int((m[G[:,:-2].ravel()]&m[G[:,1:-1].ravel()]&m[G[:,2:].ravel()]).sum())
null_adj=[];null_tri=[]; B2=50000
for _ in range(B2//250):
 z=np.tile(m,(250,1))
 for k in range(7):
  for pg in [G.ravel()<232,G.ravel()>=232]:
   q=np.flatnonzero((rings==k)&pg);z[:,q]=rng.permuted(z[:,q],axis=1)
 null_adj.extend((z[:,e1]&z[:,e2]).sum(-1));null_tri.extend((z[:,G[:,:-2].ravel()]&z[:,G[:,1:-1].ravel()]&z[:,G[:,2:].ravel()]).sum(-1))
print('conditional mask adjacency',obs_adj,np.mean(null_adj),(1+sum(np.array(null_adj)>=obs_adj))/(B2+1),'triples',obs_tri,np.mean(null_tri),(1+sum(np.array(null_tri)>=obs_tri))/(B2+1))
# For reference, source offsets of identical triples and their actual rune indices.
for i in np.flatnonzero(m[G[:,:-2].ravel()]&m[G[:,1:-1].ravel()]&m[G[:,2:].ravel()]):
 p=G[:,:-2].ravel()[i]; print('triple target',p+1,p+3,'source reversed',ix[p:p+3]+1,'indices',h[p:p+3].tolist(),'GP',gp[h[p:p+3]].tolist(),'rings',rings[p:p+3]+1)
