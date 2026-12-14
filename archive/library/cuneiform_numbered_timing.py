from pathlib import Path
import numpy as np,re
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(20261212)
t=text(13); start=91; x=seq(t)[start:1559]; d=np.r_[-1,np.diff(x)%29]
marks=list(re.finditer(r'<([1-5])>',t)); end=t.index('<.>',marks[-1].end()); bounds=np.array([len(seq(t[:m.start()]))-start for m in marks]+[len(seq(t[:end]))-start]); centers=seq(re.findall(r'<([^>]+)>',D[13]['pages'][0]['text'])[1].split('-')[1]); pagebounds=np.r_[0,np.cumsum([len(seq(p['text'])) for p in D[13]['pages']])]-start
print('bounds',bounds,'lengths',np.diff(bounds),'centres',centers,'phase residues',bounds%80)
# Fixed candidate timing rules chosen from previous discussion: reset, use tag value as phase, add/subtract tag to continuous phase, cumulative addition/subtraction.
models={'continuous':np.full(5,79),'reset':bounds[:-1]+79,'tag phase':bounds[:-1]+centers,'tag plus reset':bounds[:-1]+79+centers,'tag minus reset':bounds[:-1]+79-centers,'tag plus continuous':79+centers,'tag minus continuous':79-centers,'cumulative plus':79+np.cumsum(centers),'cumulative minus':79-np.cumsum(centers)}
# Per passage fixed edges, both endpoints inside. Score mean LLR under uniform GP rune prior, with offset 15; rotate each passage for timing null.
L=LL[1]/np.log(2)
E=[]
for name,phases in models.items():
 e=[]
 for k,(a,b) in enumerate(zip(bounds[:-1],bounds[1:])):
  ed=edges(len(d),8,80,int(phases[k]%80),28,1);ed=ed[(ed[:,0]>=a)&(ed[:,1]<b)];e.append(ed)
 E.append(e)
B=10000; ds=np.tile(d,(B+1,1))
for a,b in zip(bounds[:-1],bounds[1:]):
 ds[1:,a:b]=d[a+(np.arange(b-a)[None,:]+rng.integers(b-a,size=(B,1)))%(b-a)]
S=np.array([[L[(ds[:,ed[:,1]]-ds[:,ed[:,0]]-15)%29].mean(1) if len(ed) else np.full(B+1,np.nan) for ed in e] for e in E]).transpose(2,0,1)
# Require usable pairs for all five passages; equal passage weight prevents model exploiting sample size.
valid=np.all(np.isfinite(S[0]),axis=1); S=S[:,valid,:]; names=np.array(list(models))[valid]; E=[e for e,v in zip(E,valid) if v]
for j,n in enumerate(names): print(n,'counts',[len(ed) for ed in E[j]],'bits per pair',np.round(S[0,j],4),'mean',round(S[0,j].mean(),5))
# leave-one-passage-out select alternative, compare to continuous on held-out passage; null repeats same selection.
V=S[:,1:]-S[:,[0]]; cv=np.zeros(B+1); choices=[]
for k in range(5):
 idx=V[:,:,np.arange(5)!=k].mean(2).argmax(1);cv+=V[np.arange(B+1),idx,k]/5;choices.append(str(names[1:][idx[0]]))
print('LOPO alternative choices',choices,'gain bits/pair',cv[0],'null p',(1+sum(cv[1:]>=cv[0]))/(B+1))
# Test offset rather than timing, same edges, fixed hypotheses by passage; no new edge selection.
E0=E[0]; offsets={'normal':np.full(5,15),'number':np.arange(1,6),'15+number':15+np.arange(1,6),'15-number':15-np.arange(1,6),'tag':centers,'15+tag':15+centers,'15-tag':15-centers,'alternating zero':np.array([15,0,15,0,15]),'alternating sign':np.array([15,-15,15,-15,15])}
T=np.array([[L[(ds[:,ed[:,1]]-ds[:,ed[:,0]]-sh[k])%29].sum(1) for k,ed in enumerate(E0)] for sh in offsets.values()]).transpose(2,0,1)
for j,n in enumerate(offsets): print('offset',n,'total bits',round(T[0,j].sum(),3),'gain',round((T[0,j]-T[0,0]).sum(),3))
V=T[:,1:]-T[:,[0]]; cv=np.zeros(B+1);choices=[]
for k in range(5):
 idx=V[:,:,np.arange(5)!=k].sum(2).argmax(1);cv+=V[np.arange(B+1),idx,k];choices.append(list(offsets)[1:][idx[0]])
print('LOPO offset choices',choices,'gain bits',cv[0],'null p',(1+sum(cv[1:]>=cv[0]))/(B+1))
# Cross-marker pairs, but only same physical page, to avoid confounding existing seam rule.
e=edges(len(d),8,80,79,28,1);l,r=e.T; q=np.searchsorted(bounds[:-1],e,side='right'); p=np.searchsorted(pagebounds,e,side='right'); same=p[:,0]==p[:,1];cross=(q[:,0]!=q[:,1])&same; within=(q[:,0]==q[:,1])&same&(l>=bounds[0])&(r<bounds[-1]);print('marker crossing pairs same page',sum(cross),'within numbered passages same page',sum(within));
for label,mask in [('cross',cross),('within',within)]:
 delta=(d[r[mask]]-d[l[mask]])%29; print(label,'bits per pair shift 15',L[(delta-15)%29].mean(),'shift 0',L[delta].mean())
print('Null rotates intact movements independently within each numbered passage, not a model of actual plaintext; candidate models selected on previously explored section. No independent confirmation.')
