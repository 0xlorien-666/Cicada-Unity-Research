from pathlib import Path
import numpy as np,re
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(421239)
t=text(13); start=91; d=np.r_[-1,np.diff(seq(t)[start:1559])%29]
marks=list(re.finditer(r'<([1-5])>',t)); end=t.index('<.>',marks[-1].end()); bounds=np.array([len(seq(t[:m.start()]))-start for m in marks]+[len(seq(t[:end]))-start]); tag=seq(re.findall(r'<([^>]+)>',D[13]['pages'][0]['text'])[1].split('-')[1]); phase=(bounds-79)%80
active=lambda ph:(ph<28)|(ph>=52)
print('U33B zero-based boundaries',bounds,'lengths',np.diff(bounds),'tag indices',tag)
print('relative phases',phase,'active flags',active(phase),'starts only active',sum(active(phase[:-1])))
# exact circular shifts preserve all spacings, relative to fixed mirror clock
ctrl=active((phase[None,:-1]+np.arange(80)[:,None])%80).sum(1)
print('80 circular shifts active count histogram',np.bincount(ctrl,minlength=6),'p_low',np.mean(ctrl<=ctrl[0]),'p_high',np.mean(ctrl>=ctrl[0]))
E=edges(len(d),8,80,79,28,1); l,r=E.T; k=(r-79)%80; lab=np.searchsorted(bounds,E,side='right')-1
keep=(lab[:,0]==lab[:,1])&(lab[:,0]>=0)&(lab[:,0]<5);E=E[keep]; k=k[keep];b=lab[keep,0]; l,r=E.T
# uniform rune prior, likelihood ratio for additive mirror vs independent uniform movements
L=LL[1]/np.log(2); scores=L[(d[r]-d[l]-15)%29]
print('eligible mirror pairs',len(E),'counts by passage',np.bincount(b),'score',scores.sum())
# Three pre-defined address styles: single pair rank, prefix/suffix length, plus modulo 5 channel. Compare selected pairs to unselected within each passage.
def masks(a):
 v=a[b];return np.array([k==v,k<v,k>=v,k%5==v%5])
M=masks(tag); names=['exact rank','rank below tag','rank at/above tag','same rank mod5']
# fixed masks, no fitting. Rotate k ranks within each frame via a common offset per passage, preserving structure and scores; also permute the 5 tag assignments exactly.
import itertools
B=20000
# contrast average of per-passage selected-minus-unselected; only use passages with both groups; minimum 2 passages.
def contrast(m):
 out=[]
 for a in m:
  v=[]
  for j in range(5):
   x=a&(b==j); y=(~a)&(b==j)
   if x.any() and y.any():v.append(scores[x].mean()-scores[y].mean())
  out.append(np.mean(v) if len(v)>=2 else np.nan)
 return np.array(out)
obs=contrast(M); print('fixed tag results')
for n,m,c in zip(names,M,obs):print(n,'count',m.sum(),'bits selected',scores[m].sum(),'contrast',c)
# shuffle tag across five passages; exact family maximum two-sided studentization against this distribution
Q=np.array([contrast(masks(np.array(a))) for a in itertools.permutations(tag)])
mu=np.nanmean(Q,0); sd=np.nanstd(Q,0); Z=np.abs((Q-mu)/sd); zo=np.abs((obs-mu)/sd); print('tag permutation count',len(Q),'valid',np.isfinite(Q).sum(0),'fixed p',np.nanmean(Z>=zo-1e-12,0),'family p',np.mean(np.nanmax(Z,axis=1)>=np.nanmax(zo)-1e-12))
# test whether known mirror score enriched inside numbered region at all; use intact page rotations, retain page identity and edges.
pagebounds=np.r_[0,np.cumsum([len(seq(p['text'])) for p in D[13]['pages']])]-start
E=edges(len(d),8,80,79,28,1);l,r=E.T; p=np.searchsorted(pagebounds,E,side='right'); same=p[:,0]==p[:,1]; within=(l>=bounds[0])&(r<bounds[-1]); outside=(r<bounds[0])|(l>=bounds[-1]); print('same page inside/outside',sum(same&within),sum(same&outside))
# restrict comparison to physical pages that contain both classes; page-weighted contrast.
classes=[]
for pp in np.unique(p[:,0]):
 a=same&within&(p[:,0]==pp); b0=same&outside&(p[:,0]==pp)
 if a.any() and b0.any():classes.append((pp,a,b0))
print('shared pages',[(int(pp),int(a.sum()),int(b0.sum())) for pp,a,b0 in classes]); ds=np.tile(d,(B+1,1))
for lo,hi in zip(pagebounds[:-1],pagebounds[1:]):
 lo=max(8,lo);hi=min(len(d),hi)
 if hi>lo:ds[1:,lo:hi]=d[lo+(np.arange(hi-lo)[None,:]+rng.integers(hi-lo,size=(B,1)))%(hi-lo)]
S=L[(ds[:,r]-ds[:,l]-15)%29]; q=np.mean([S[:,a].mean(1)-S[:,b0].mean(1) for pp,a,b0 in classes],axis=0);print('inside vs outside mean bits/pair contrast',q[0],'one-sided p',(1+sum(q[1:]>=q[0]))/(B+1),'two-sided p',(1+sum(abs(q[1:]-q[1:].mean())>=abs(q[0]-q[1:].mean())))/(B+1))
print('All exploratory; tag rank convention and zone interpretation not established; page rotations and tag permutations test specific null models only.')
