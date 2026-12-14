import numpy as np
from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
h=seq(text(15)); d=np.r_[-1,np.diff(h.astype(int))%29]; g=gp%29
prior=np.ones(29)
for s in range(7):np.add.at(prior,decode(s),1)
prior/=prior.sum(); uniform=np.ones(29)/29
centers=range(11,308,50); edges=[(c-k,c+k) for c in centers for k in range(1,26) if c-k>=9 and c+k<308]; fs=np.flatnonzero(h==0)
anchors={230:.23,231:.39,**{i:.42 for i in range(297,308)}}
print('anchor count',len(anchors),'F',fs.tolist(),'mirror edges',len(edges),'unique endpoint count',len(set(sum(([a,b] for a,b in edges),[]))))
print('anchor index,d,possible zero-key plaintext indices,mirror partners')
for i,w in anchors.items():print(i,int(d[i]),np.flatnonzero(g==d[i]).tolist(),[(b if a==i else a,12 if a==i else -12) for a,b in edges if i in (a,b)])
print('F index,d,previous,following,mirror partners')
for i in fs:print(i,int(d[i]),int(h[i-1]),int(h[i+1]),[(b if a==i else a,12 if a==i else -12) for a,b in edges if i in (a,b)])
# Key mixture: explicit zero forcing plus fresh uniform on 0..29 folded to 0. Pair conditional relation with reliability f; independent model otherwise.
def keyprior(w):
 k=np.ones(29)*(1-w)/30;k[0]=w+2*(1-w)/30;return k
def entropy(p):return -np.sum(p[p>0]*np.log2(p[p>0]))
def post(a,b,w,f,pr):
 # b is mirrored partner, shift from a to b determined by index order
 shift=12 if b>a else -12
 ka=(d[a]-g)%29;kb=(d[b]-g)%29
 k0=keyprior(w);k1=keyprior(0)
 joint=pr[:,None]*pr[None,:]*k0[ka,None]*((1-f)*k1[kb][None,:]+f*((kb[None,:]-ka[:,None])%29==shift%29))
 joint/=joint.sum();return joint.sum(1),joint.sum(0)
for prname,pr in [('uniform',uniform),('LP1 frequency',prior)]:
 print('prior',prname,'entropy',entropy(pr))
 for a,w in anchors.items():
  for l,r in edges:
   if a not in (l,r):continue
   b=r if l==a else l
   for f in [0,.6,.8,1]:
    pa,pb=post(a,b,w,f,pr)
    print('a,b,f',a,b,f,'H',round(entropy(pa),3),round(entropy(pb),3),'top a',[(int(j),round(pa[j],3)) for j in np.argsort(pa)[-3:][::-1]],'top b',[(int(j),round(pb[j],3)) for j in np.argsort(pb)[-3:][::-1]])
# Page end evidence only, given fixed model; probability of no forbidden values, count null using body differential histogram.
valid=np.isin(d,list(set(g)));print('zero compatible',sum(valid[list(anchors)]),'of',len(anchors),'p55',sum(valid[297:]),'of 11','body',sum(valid[1:]),'of 307')
# Test fixed anchor positions for enrichment using random positions from same page. Preserve page split and counts.
rng=np.random.default_rng(1229);B=100000
v1=valid[1:232];v2=valid[232:];s1=rng.hypergeometric(v1.sum(),len(v1)-v1.sum(),2,B);s2=rng.hypergeometric(v2.sum(),len(v2)-v2.sum(),11,B)
print('anchor enrichment null',sum(s1+s2>=sum(valid[list(anchors)])),B,'p55 only',sum(s2>=sum(valid[297:])))
