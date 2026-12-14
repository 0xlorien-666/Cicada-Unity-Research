# Reproduce the known lag-five echo, then check its location within the token.
import numpy as np, zipfile,json
from pathlib import Path
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')]
rng=np.random.default_rng(330105)
B=20000
# All contiguous rune tokens across line breaks; page and heading breaks end tokens.
labels=['inside len>=7','first possible echo (offset 5)','later possible echo','last possible echo','not last possible echo','two-step echo continuation','lag 10 within len>=11']
obs=np.zeros(len(labels),int);n=np.zeros(len(labels),int);sim=np.zeros((B,len(labels)),int)
for s in range(7,16):
 for p in D[s]['pages']:
  x=[];w=[];st=0
  for c in p['text']+'-':
   if c in a:x.append(a.index(c))
   elif c in '-.<>':
    if len(x)>st:w.append(np.arange(st,len(x)));st=len(x)
  x=np.array(x);N=len(x)
  if N<11:continue
  eq=np.zeros(N,bool);eq[5:]=x[5:]==x[:-5]
  eq10=np.zeros(N,bool);eq10[10:]=x[10:]==x[:-10]
  u=[v for v in w if len(v)>=7];v=[v for v in w if len(v)>=11]
  def cat(l):return np.concatenate(l) if l else np.array([],int)
  ids=[cat([q[5:] for q in u]),np.array([q[5] for q in u],int),cat([q[6:] for q in u]),np.array([q[-1] for q in u],int),cat([q[5:-1] for q in u]),cat([q[6:] for q in u]),cat([q[10:] for q in v])]
  # For pairs with previous match, compute joint hits rather than a conditional denominator; preserve actual lag5 event clusters in the circular shift.
  joint=eq&np.roll(eq,1);joint[:6]=False
  sh=rng.integers(0,N-10,B)
  for j,ii in enumerate(ids):
   f=joint if j==5 else eq10 if j==6 else eq
   # restrict all comparisons to positions >=10 for equal-length circular shifts. For first 10 positions use a separate fixed contribution omitted entirely.
   ii=ii[ii>=10];obs[j]+=sum(f[ii]);n[j]+=len(ii);sim[:,j]+=f[10+(ii[None,:]-10+sh[:,None])%(N-10)].sum(1)
print('feature; observed; opportunities; random mean; upper-tail p')
for j,l in enumerate(labels):print(l,obs[j],n[j],round(sim[:,j].mean(),3),(1+sum(sim[:,j]>=obs[j]))/(B+1))
# Contrasts: first vs later and last vs earlier, evaluated on same eligible words. Counts converted to rates.
for u,v in [(1,2),(3,4)]:
 a=obs[u]/n[u]-obs[v]/n[v];r=sim[:,u]/n[u]-sim[:,v]/n[v];print('contrast',labels[u],labels[v],a,'null mean',r.mean(),'two-sided p',(1+sum(abs(r-r.mean())>=abs(a-r.mean())))/(B+1))
