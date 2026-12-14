from pathlib import Path
exec(Path(__file__).with_name('mirror_grammar_followup.py').read_text().split('for name,(x,period')[0])
rng=np.random.default_rng(1033)
# Keep full records, use SAME simulated observations for all four orders.
texts=[decode(16),decode(17)]
N=1000
for name,(x,period,phase,kmax,shift,single) in units.items():
 dd,recs=records(x,period,phase,kmax,shift,single); vs=[v for _,_,v in recs if len(v)==kmax];n=len(vs)
 if not n:continue
 print(name,'full records',n,'pairs',n*kmax,flush=True)
 for f in [.9,1.]:
  orders=[(False,False),(False,True),(True,False),(True,True)]
  def all_scores(v):
   return np.array([sum(score_batch(z[:,::-1] if inv else z,f,rev) for z in v) for rev,inv in orders])
  act=all_scores([v[None,:] for v in vs])[:,0];
  q=f*pr+(1-f)/29
  null=all_scores([rng.choice(29,(N,kmax),p=q) for _ in vs]).max(0); cut=np.quantile(null,.95)
  sh=all_scores([np.array([rng.permutation(v) for _ in range(N)]) for v in vs]).max(0)
  # Actual independent solved LP2 snippets (short corpus; sampled with replacement). Generate observations at exact fidelity or noisy copies.
  powers=[]
  for rev,inv in orders:
   plant=[]
   for _ in vs:
    xx=np.array([t[j:j+2*kmax] for t in texts for j in range(len(t)-2*kmax+1)])
    xx=xx[rng.integers(len(xx),size=N)]; vv=R[xx[:,::2],xx[:,1::2]];vv=(-vv)%29 if rev else vv
    noise=rng.random(vv.shape)>f;vv[noise]=rng.integers(29,size=noise.sum());plant.append(vv[:,::-1] if inv else vv)
   powers.append(np.mean(all_scores(plant).max(0)>cut))
  print('f',f,'observed',np.round(act,3),'p iid',(1+sum(null>=max(act)))/(N+1),'p shuffle',(1+sum(sh>=max(act)))/(N+1),'cut',round(cut,3),'heldout LP2 snippet detection',np.round(powers,3),flush=True)
# Exact ambiguity from each shift difference if both letters unknown
n=np.bincount(R.ravel(),minlength=29)
print('pair candidate counts min/max',n.min(),n.max(),'counts',n.tolist(),'mean uniform',n.mean())
for name,(x,*p) in units.items():
 _,recs=records(x,*p);v=np.concatenate([v for _,_,v in recs]);print(name,'median compatible pairs',np.median(n[v]),'log2 count product',np.log2(n[v]).sum(),'mean per pair',np.mean(np.log2(n[v])))
