from pathlib import Path
import numpy as np,re,zipfile,pandas as pd,hashlib
from sympy import primerange
import textblob
R=Path(__file__).parent
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; GP=np.array(list(primerange(2,110))); prime=np.zeros(160000,bool);prime[list(primerange(2,len(prime)))]=1
# Obtain the public community transcription if the local input is absent.
# For the p56 control, place cicada5-research.zip in cicada_work/.
source=R/'wing_recurrence_source.txt'
if source.exists():
 raw=source.read_text()
else:
 import urllib.request,json
 url='https://raw.githubusercontent.com/yo-yo-yo-jbo/cicada_tools/main/liber_primus/012_wing_tree/section.json'
 with urllib.request.urlopen(url,timeout=30) as response: doc=json.load(response)
 raw=''.join('#'+str(p['number'])+'\n'+p['text']+'\n' for p in doc['pages'])
sections=re.findall(r'#(\d+)\n([^#]+)',raw); t=''.join(s.replace('\n','') for _,s in sections)
x=[];cuts=[0];edges=[];wordcuts=[0];prev=False
for ch in t:
 if ch in A:
  if prev:edges.append(len(x)-1)
  x.append(A.index(ch));prev=True
 else:
  if prev:wordcuts.append(len(x))
  prev=False
  if ch=='.' and len(x)>cuts[-1]:cuts.append(len(x))
x=np.array(x);edges=np.array(edges);cuts=np.array(cuts);assert len(x)==1433 and GP[x].sum()==74431 and cuts[-1]==len(x)
print('Source sha256',hashlib.sha256(raw.encode()).hexdigest(),'runes',len(x),'GP',GP[x].sum(),'units',len(cuts)-1)
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  ch=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(ch)
  if ch in mp:out.append(mp[ch])
 return np.array(out,int)
counts=np.ones((29,29))*10; f=next(Path(textblob.__file__).parent.rglob('en-spelling.txt'));dictionary=set()
for l in f.read_text().splitlines():
 p=l.split()
 if len(p)==2 and p[1].isdigit():
  v=enc(p[0]);np.add.at(counts,(v[:-1],v[1:]),int(p[1]));dictionary.add(tuple(v))
log=np.log2(counts/counts.sum(1,keepdims=True)*29)
N=29**3-1;a=np.zeros(N+3,dtype=int);a[:3]=[1,0,0]
for i in range(N):a[i+3]=(-3*a[i]+11*a[i+1]-6*a[i+2])%29
assert np.array_equal(a[-3:],a[:3]) and len(set(map(tuple,np.lib.stride_tricks.sliding_window_view(a,3)[:N])))==N
a=a[:N];print('period',N,'first terms',a[:12].tolist());tr=edges[edges+1<780];te=edges[edges>=780];train_units=cuts[1:]<=780;test_units=cuts[:-1]>=780
print('train/test edges',len(tr),len(te),'raw scores',log[x[tr],x[tr+1]].mean(),log[x[te],x[te+1]].mean())
base_sums=np.add.reduceat(GP[x],cuts[:-1]);obs=prime[base_sums];target=np.flatnonzero(obs&train_units);heldtarget=np.flatnonzero(obs&test_units);print('prime checkpoints train/heldout',target.tolist(),heldtarget.tolist())
policies={'advance all':np.zeros(len(x),bool),'skip all F':x==0,'skip p27 address 27':np.arange(len(x))==27};assert x[27]==0
best=None;primebest=None
for name,skip in policies.items():
 clk=np.cumsum(~skip)-(~skip)
 for dr in (1,-1):
  data=[]
  for st in range(0,N,256):
   phase=np.arange(st,min(st+256,N));y=(x[None,:]-a[(phase[:,None]+dr*clk)%N])%29;y[:,skip]=x[skip];S=np.add.reduceat(GP[y],cuts[:-1],axis=1)
   data.append(np.column_stack([log[y[:,tr],y[:,tr+1]].mean(1),log[y[:,te],y[:,te+1]].mean(1),prime[S[:,target]].sum(1),prime[S[:,heldtarget]].sum(1),(S[:,target]==base_sums[target]).sum(1),(S[:,heldtarget]==base_sums[heldtarget]).sum(1)]))
  ts,vs,ps,hs,eq,eh=np.concatenate(data).T;i=int(np.argmax(ts));j=int(np.argmax(ps+ts/100));pct=float(np.mean(vs<=vs[i]));print(name,dr,'train winner phase',i,'train/test',round(ts[i],5),round(vs[i],5),'test percentile',round(100*pct,2),'retrospective best test',round(vs.max(),5),'prime winner',j,'train/held prime',int(ps[j]),int(hs[j]),'held language',round(vs[j],5),'exact train >=1/2/3',[int(sum(eq>=v)) for v in (1,2,3)])
  cand=(float(ts[i]),name,dr,i,float(vs[i]),pct)
  if best is None or cand>best:best=cand
  cand=(int(ps[j]),float(ts[j]),name,dr,j,int(hs[j]),float(vs[j]))
  if primebest is None or cand>primebest:primebest=cand
print('TOTAL',len(policies)*2*N,'best language',best,'best prime',primebest)
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
c=d[d.page==56].rune.to_numpy();assert len(c)==85 and c[56]==0
c=np.delete(c,56);k=(np.array(list(primerange(2,1000)))[:84]-1)%29;plain=(c-k)%29
phase=761;syn=(plain+a[(phase+np.arange(84))%N])%29;ed=np.arange(83);ts=ed[:41];vs=ed[42:];cuts2=np.array([0,19,40,61]);target2=np.add.reduceat(GP[plain],cuts2)
for name,ct in [('synthetic positive',syn),('actual prime-clock negative',c)]:
 candidates=(ct[None,:]-a[(np.arange(N)[:,None]+np.arange(84))%N])%29;trv=log[candidates[:,ts],candidates[:,ts+1]].mean(1);tev=log[candidates[:,vs],candidates[:,vs+1]].mean(1);i=int(np.argmax(trv));s=np.add.reduceat(GP[candidates],cuts2,axis=1);matches=(candidates==plain).sum(1)
 print(name,'language winner phase',i,'train/test',round(trv[i],5),round(tev[i],5),'matching known',int(matches[i]),'max matches',int(matches.max()),'exact checksum survivors first one/two/all',[int(sum((s[:,:j]==target2[:j]).all(1))) for j in [1,2,4]])
_,name,dr,i,*_=best;skip=policies[name];clk=np.cumsum(~skip)-(~skip);y=(x-a[(i+dr*clk)%N])%29;y[skip]=x[skip]
wc=np.unique(wordcuts+[len(x)]);ww=[(int(i),int(j)) for i,j in zip(wc[:-1],wc[1:]) if j-i>=3]
for title,v in [('raw',x),('language winner',y)]:print(title,'word dictionary hits length>=3 train/test',[(sum(tuple(v[i:j]) in dictionary for i,j in ww if (j<=780 if s==0 else i>=780)),sum((j<=780 if s==0 else i>=780) for i,j in ww)) for s in (0,1)])
