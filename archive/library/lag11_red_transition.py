import zipfile,json,re,numpy as np
from pathlib import Path
from sklearn.linear_model import LogisticRegression
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
T={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
P={p:seq(t) for p,t in T.items()}
red={p:np.zeros(len(x),bool) for p,x in P.items()}
for p,t in T.items():
 for m in re.finditer(r'<([^>]*)>',t):
  start=len(seq(t[:m.start()]));red[p][start:start+len(seq(m[1]))]=True
caps=json.loads(zipfile.ZipFile(root/'cicada5-research.zip').read('cicada5/red/redcaps.json'))
cap={v['page'] for v in caps if int(v['section'][:3])>=7 and v['page']<56}
q=np.array([p for p in range(1,56) if len(P[p-1])>=11 and len(P[p])>=11]);odd=q%2==1
H=np.stack([(P[p][:11]-P[p-1][-11:])%29==15 for p in q]);h=H.sum(1)
F=np.array([[red[p].any(),red[p][:11].any(),p in cap,red[p-1].any(),red[p-1][-11:].any(),p-1 in cap,p in [3,8,15,23,27,33,40,54]] for p in q],int)
names=['incoming red block','incoming first11 red','incoming drop cap','outgoing red block','outgoing last11 red','outgoing drop cap','section start']
print('seams',len(q),'hit count',h.sum(),'red pages',[p for p in P if red[p].any()],'cap pages',sorted(cap))
# within parity permute whole seam hit counts; statistic stratified covariance with flag, correcting for differences in group sizes.
X=F.astype(float)
for g in [odd,~odd]: X[g]-=X[g].mean(0)
rng=np.random.default_rng(421);B=40000;null=np.tile(h,(B,1))
for g in [odd,~odd]:null[:,g]=h[g][np.argsort(rng.random((B,g.sum())),axis=1)]
v=null@X;obs=h@X;mu=v.mean(0);sd=v.std(0);zz=(obs-mu)/np.where(sd>0,sd,1);zn=(v-mu)/np.where(sd>0,sd,1)
for j,n in enumerate(names):
 print(n,'odd marked/unmarked',[(int(h[odd&(F[:,j]==k)].sum()),int((odd&(F[:,j]==k)).sum()*11)) for k in [1,0]],'even marked/unmarked',[(int(h[~odd&(F[:,j]==k)].sum()),int((~odd&(F[:,j]==k)).sum()*11)) for k in [1,0]],'z',round(zz[j],3),'p',(1+sum(abs(zn[:,j])>=abs(zz[j])))/(B+1),'adjusted',(1+sum(np.max(abs(zn),axis=1)>=abs(zz[j])))/(B+1))
# Direct pairwise red mark analysis with per-seam controls, only destinations where both marked/unmarked positions occur.
M=np.stack([red[p][:11] for p in q]);N=np.stack([red[p-1][-11:] for p in q]);
for name,m in [('head',M),('tail',N),('either',M|N)]:
 print('individual',name,'marked',int(H[m].sum()),int(m.sum()),'unmarked',int(H[~m].sum()),int((~m).sum()))
# heldout predictive gain; each model compared to parity-only. regularization fixed, no best model selection on test.
y=H.ravel().astype(int);base=np.repeat(odd[:,None],11,axis=0).astype(int);p=np.repeat(q,11)
for j,n in enumerate(names):
 f=np.repeat(F[:,j:j+1],11,axis=0);XX=np.c_[base,f,base*f]; gains=[]
 for split in [p<27,p>=27]:
  def ll(x):
   model=LogisticRegression(C=.5).fit(x[split],y[split]);pr=model.predict_proba(x[~split])[:,1];return np.sum(y[~split]*np.log2(pr)+(1-y[~split])*np.log2(1-pr))
  gains.append(ll(XX)-ll(base))
 print('heldout',n,np.round(gains,3),round(sum(gains),3))
print('odd seam hit pages',[(int(p),int(k),int(f[0]),int(f[1])) for p,k,f in zip(q[odd],h[odd],F[odd]) if k])
