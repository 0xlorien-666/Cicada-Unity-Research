import numpy as np, zipfile,json,hashlib,ast
from pathlib import Path
from scipy.stats import binomtest
root=Path('/mnt/data/recovered/cicada_tools-main.zip')
z=zipfile.ZipFile(root); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
sections={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
pages={p['number']:np.array([A.index(c) for c in p['text'] if c in A]) for i in range(7,18) for p in sections[i]['pages']}
old=ast.parse(Path('/mnt/data/hollow_audit.py').read_text()); saved={n.targets[0].id:ast.literal_eval(n.value) for n in old.body if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ('p54','p55')}
for p in (54,55):
 a=pages[p]; b=np.array([A.index(c) for c in saved['p'+str(p)] if c in A]); print('archive match',p,np.array_equal(a,b),len(a),len(b))
h=np.r_[pages[54],pages[55]]; print('F positions',np.flatnonzero(h==0)+1); core=h.reshape(14,22)[3:-3,3:-3].ravel()[::-1];print('core',len(core), 'F',sum(core==0));print('core pairs 27,14',sum(core[64:]==27*core[:64]%29),sum(core[64:]==14*core[:64]%29)); print('core matched positions',np.flatnonzero(core[64:]==27*core[:64]%29));
# freeze both lags and forward multiplier, page-specific shuffle retaining F positions; independent sections only 7..14, no tuned parameter.
rng=np.random.default_rng(54155);N=10000; lags=(88,215); all_obs=np.zeros(2,int); all_null=np.zeros((N,2),int); rows=[]
for sid in range(7,18):
 pp=sections[sid]['pages']; a=np.concatenate([pages[p['number']] for p in pp]); pg=np.repeat([p['number'] for p in pp],[len(pages[p['number']]) for p in pp]); groups=[np.flatnonzero((pg==p['number'])&(a!=0)) for p in pp]; pairs=[]
 for lag in lags:
  i=np.arange(max(0,len(a)-lag));j=i+lag; valid=(a[i]!=0)&(a[j]!=0);i=i[valid];j=j[valid];pairs.append((i,j))
 def stats(m):return np.stack([(m[:,j]==14*m[:,i]%29).sum(1) for i,j in pairs],axis=1)
 obs=stats(a[None])[0]; ns=[]
 for _ in range(N//250):
  m=np.tile(a,(250,1));
  for g in groups:m[:,g]=rng.permuted(m[:,g],axis=1)
  ns.append(stats(m))
 ns=np.concatenate(ns); mu=ns.mean(0); tails=(ns>=obs).sum(0); print('section',sid,pp[0]['number'],pp[-1]['number'],'n',len(a),'pairs',[len(i) for i,j in pairs],'obs',obs,'null mean',np.round(mu,2),'tails',tails)
 if sid<=14:all_obs+=obs;all_null+=ns
print('HELDOUT aggregate',all_obs,all_null.mean(0),(all_null>=all_obs).sum(0),'N',N)
# independent candidate: for each adjacent page pair (within section), use the last 76 runes of later page and align to start of earlier offset 17, derived from 232-215; compare frozen offset and multiplier (later page first 76). also page boundary relative lag of 88, cross only.
print('BOUNDARY RELATIVE: start earlier index 17 (zero based) and later first 76')
O=0; null=np.zeros(N,int)
for p in range(54):
 a,b=pages[p],pages[p+1]; k=min(len(a)-17,len(b),76)
 if k<=0:continue
 x=a[17:17+k]; y=b[:k]; valid=(x!=0)&(y!=0); obs=sum((y==14*x%29)&valid); O+=obs
 g=np.flatnonzero(b!=0); out=[]
 for _ in range(N//250):
  m=np.tile(b,(250,1));m[:,g]=rng.permuted(m[:,g],axis=1);out.append(((m[:,:k]==14*x%29)&valid).sum(1))
 q=np.concatenate(out);null+=q
 if obs>=7:print('candidate boundary',p,p+1,'obs',obs,'n',sum(valid),'tail',(q>=obs).sum())
print('heldout boundaries total',O,null.mean(),(null>=O).sum(),N)
