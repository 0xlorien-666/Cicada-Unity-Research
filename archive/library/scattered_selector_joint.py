from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from itertools import combinations
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
# Exclude all sections with reported rigid programs, even weak ones; within physical pages, omit last/first 11 and zero movements.
# Test whether two scattered reuse rules aimed at the same target occur together, independently, or exclusively.
links=[(28,24),(4,4),(20,19),(50,27)]
sections=[7,9,11,12] # Cross, Roots, Mayfly, Wing, no known section mirror/delay programs
pages=[]
for s in sections:
 for p in D[s]['pages']:
  x=seq(p['text']);d=np.r_[-1,np.diff(x)%29];i=np.arange(51,len(d)-11); v=np.stack([d[i],*[d[i-lag] for lag,sh in links]],1);v=v[(v>0).all(1)];pages.append((p['number'],v))
print('pages',len(pages),'targets',sum(len(v) for p,v in pages),'page IDs',[p for p,v in pages]);rng=np.random.default_rng(3301421)
# Triple model: if both keys equal target key minus shifts, differences share plaintext target. Marginalize target residue exactly.
def table(w):
 f=np.bincount(G,weights=w,minlength=29);a,b=np.indices((29,29));t=np.arange(29);L=29*np.sum(f[t]*f[(t-a[:,:,None])%29],axis=2)[:,0];T=29**2*np.sum(f[t]*f[(t-a[:,:,None])%29]*f[(t-b[:,:,None])%29],axis=2);return L,T
# Both models account for conditioning on nonzero differences by renormalizing on exact 28^3 possible triples.
# To avoid overparameterization, compare fixed 0.1 marginal copy rates, correlation endpoints and independent.
def model(v,j,k,L,T):
 a=(v[:,0]-v[:,j+1]-links[j][1])%29;b=(v[:,0]-v[:,k+1]-links[k][1])%29
 return np.stack([np.ones(len(v)),L[a],L[b],T[a,b]],1)
q=np.indices((28,28,28)).reshape(3,-1).T+1
mix=np.array([[.8,.1,.1,0],[.81,.09,.09,.01],[.9,0,0,.1]])
for name,w in [('LP1',weights),('uniform',np.ones(29)/29)]:
 L,T=table(w); scores=[];page_scores=[]
 for j,k in combinations(range(4),2):
  # q columns target, source j, source k
  a=(q[:,0]-q[:,1]-links[j][1])%29;b=(q[:,0]-q[:,2]-links[k][1])%29;norm=np.stack([np.ones(len(q)),L[a],L[b],T[a,b]],1).mean(0)
  out=[]
  for p,v in pages:
   z=model(v,j,k,L,T);ll=np.log2((z/norm)@mix.T).sum(0);out.append(ll)
  out=np.array(out);score=out.sum(0);page_scores.append(out);scores.append(score);print(name,links[j],links[k],'bits exclusive/independent/shared',score.round(3),'gain shared minus independent halves',[(o[:,2]-o[:,1]).sum().round(3) for o in np.array_split(out,2)])
 # aggregate composite likelihood, not independent across pairs; page sign/bootstrap uncertainty only
 ps=np.array(page_scores).sum(0);contrast=ps[:,2]-ps[:,1];idx=rng.integers(len(pages),size=(20000,len(pages)));boot=contrast[idx].sum(1);print(name,'composite shared vs independent bits',contrast.sum(),'page bootstrap 95%',np.quantile(boot,[.025,.975]),'halves',[(o[:,2]-o[:,1]).sum() for o in np.array_split(ps,2)])
 print(name,'composite exclusive vs independent bits',(ps[:,0]-ps[:,1]).sum())
# synthetic power at actual number of targets, independent triples, oracle pairs (optimistic), compare common selector vs independent.
N=sum(len(v) for p,v in pages);L,T=table(weights);a=(q[:,0]-q[:,1]-24)%29;b=(q[:,0]-q[:,2]-4)%29;Z=np.stack([np.ones(len(q)),L[a],L[b],T[a,b]],1);Z/=Z.mean(0);p=Z@mix.T;p/=p.sum(0);v=np.log2(p[:,2]/p[:,1]);s=[]
# aggregate exact differences into 29x29 cells for efficient multinomial simulations
keys=a*29+b;u=np.unique(keys,return_index=True)[1];pr=np.stack([np.bincount(keys,weights=p[:,i],minlength=841) for i in [1,2]]);mask=pr[0]>0;vv=np.log2(pr[1,mask]/pr[0,mask]);sim=[rng.multinomial(N,k[mask],size=4000)@vv for k in pr];print('optimistic iid triple synthetic power common vs independent',np.mean(sim[1]>np.quantile(sim[0],.95)))
print('Caveats: hypothesized GP model and fixed .1 rates, zero-movement conditioning, overlapping triples and unmodeled rules; composite scores are not independent evidence. No plaintext inferred.')
# Exact joint likelihood over all 4 links (no repeated counting of pair evidence).
from itertools import product
bits=np.array(list(product([0,1],repeat=4)),int);sizes=bits.sum(1)
mix4=np.stack([np.where(sizes==0,.6,np.where(sizes==1,.1,0)),.1**sizes*.9**(4-sizes),np.where(sizes==0,.9,np.where(sizes==4,.1,0))]); shifts=np.r_[0,[s for l,s in links]]
for name,w in [('LP1',weights),('uniform',np.ones(29)/29)]:
 f=np.bincount(G,weights=w,minlength=29);K=np.arange(29);norm=[];groups=[]
 for bb in bits:
  group=np.r_[0,np.flatnonzero(bb)+1];groups.append(group);norm.append(np.prod(1-f[(shifts[group,None]-K)%29],axis=0).mean()/(28/29)**len(group))
 norm=np.array(norm);ps=[]
 for p,v in pages:
  # source key = target key - shift
  F=f[(v[:,:,None]+shifts[None,:,None]-K[None,None,:])%29];z=np.stack([29**(len(g)-1)*np.prod(F[:,g,:],axis=1).sum(1) for g in groups],1)
  # target-only factor is sum over k =1.
  ll=np.log2((z@mix4.T)/(mix4@norm)).sum(0);ps.append(ll)
 ps=np.array(ps);contrast=ps[:,2]-ps[:,1];boot=contrast[rng.integers(len(pages),size=(20000,len(pages)))].sum(1);print('EXACT JOINT',name,'bits exclusive/independent/shared',ps.sum(0),'shared minus independent',contrast.sum(),'95% page bootstrap',np.quantile(boot,[.025,.975]),'halves',[a.sum() for a in np.array_split(contrast,2)],'exclusive minus independent',(ps[:,0]-ps[:,1]).sum())
