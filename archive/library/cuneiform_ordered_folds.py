from pathlib import Path
import numpy as np, re, itertools
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(421308)
# U33B as defined by report, excluding U39; same counter as prior tests.
t=text(13); full=seq(t); start=91; stop=1559; x=full[start:stop]; d=np.r_[-1,np.diff(x)%29]
marks=list(re.finditer(r'<([1-5])>',t)); end=t.index('<.>',marks[-1].end()); bounds=np.array([len(seq(t[:m.start()]))-start for m in marks]+[len(seq(t[:end]))-start]); print('Numbered passage bounds, U33B zero based:',bounds.tolist(),'lengths',np.diff(bounds).tolist())
head=re.findall(r'<([^>]+)>',D[13]['pages'][0]['text']); print('heading',head[:2]); a=seq(head[1].split('-')[1]); print('five-rune heading word centres:',a.tolist()); assert len(a)==5
E=edges(len(d),8,80,79,28,1); u,v=d[E[:,0]],d[E[:,1]]; labels=np.searchsorted(bounds,E,side='right')-1
keep=(labels[:,0]==labels[:,1])&(labels[:,0]>=0)&(labels[:,0]<5)&(u>0)&(v>0); E=E[keep]; u=u[keep];v=v[keep]; b=labels[keep,0]; delta=(v-u)%29
print('Within numbered passages, nonzero disjoint mirror pairs:',np.bincount(b,minlength=5).tolist(),'total',len(u))
# Treat zero as fixed for inversion; a convention, not projective inversion.
z=np.arange(29); inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)]); f=np.bincount(G,weights=weights,minlength=29); L=f[(z[:,None]-z[None,:])%29]
def table(fun):
 R=f[(z[:,None]-fun[None,:]-15)%29]; J=L@R.T/29; M=J[z[None,:],(z[:,None]+z[None,:])%29]; M[:,0]=0;M[(z[:,None]+z[None,:])%29==0]=0;return M/M.sum(1,keepdims=True)
base=table(z); cache={}
def logtable(fun):
 k=tuple(fun); 
 if k not in cache:
  Q=table(fun); ratio=np.divide(Q,base,out=np.ones_like(Q),where=base>0);cache[k]=np.log2(.5+.5*ratio)
 return cache[k]
orders=list(itertools.permutations(range(5))); vals=[]; lut=[]; desc=[]
for sign in (1,-1):
 for order in orders:
  fun=z.copy(); l=[]
  for i in order:
   fun=(a[i]+sign*inv[(fun-a[i])%29])%29;l.append(logtable(fun))
  Q=np.stack(l);lut.append(Q);vals.append(Q[b,delta,u]);desc.append((sign,order))
vals=np.array(vals).T; lut=np.array(lut); print('models',len(desc),'unique cumulative maps',len(cache))
for j in [0,119,120,239]:print('fixed sign/order',desc[j],'bits per passage',[round(vals[b==i,j].sum(),3) for i in range(5)],'total',round(vals[:,j].sum(),3))
# leave one passage out; select sign/order on the other four. Repeat selection in null.
B=5000; cdf=np.cumsum(base[delta],axis=1);cdf[:,-1]=1
obs=0;choices=[]
for k in range(5):
 j=vals[b!=k].sum(0).argmax();obs+=vals[b==k,j].sum();choices.append((k+1,desc[j],round(vals[b==k,j].sum(),3)))
print('LOPO choices',choices,'total heldout bits',round(obs,4))
null=[];fixed=[]
for off in range(0,B,100):
 uu=(rng.random((100,len(u),1))>cdf[None]).sum(-1)
 # models x draws x pairs
 V=lut[:,b[None,:],delta[None,:],uu]; tot=V.sum(-1); s=0
 for k in range(5):
  t=V[:,:,b==k].sum(-1); j=(tot-t).argmax(0);s+=t[j,np.arange(len(uu))]
 null.extend(s);fixed.extend(tot[0])
print('heldout conditional null p', (1+sum(np.array(null)>=obs))/(B+1)); print('fixed forward + inversion bits',vals[:,0].sum(),'conditional p',(1+sum(np.array(fixed)>=vals[:,0].sum()))/(B+1))
print('Rank of printed order among 120 permutations, sign + / -:',1+sum(vals[:,:120].sum(0)>vals[:,0].sum()),1+sum(vals[:,120:].sum(0)>vals[:,120].sum()))
# exact commutation check for the five maps, with zero fixed inversion
maps=[(v+inv[(z-v)%29])%29 for v in a]; print('Noncommuting pairs',sum(not np.array_equal(maps[i][maps[j]],maps[j][maps[i]]) for i,j in itertools.combinations(range(5),2)),'of 10')
print('Assumptions: five centres from last word of lower red heading, cumulative compositions, 50% mixture with additive mirror; conditional on observed pair differences and nonzero movements, iid solved-LP1 GP frequencies and uniform latent key. Data previously explored; no independent confirmation.')
