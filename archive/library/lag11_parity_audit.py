import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.stats import binomtest, fisher_exact
from sklearn.linear_model import LogisticRegression
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
W={p:[v for t in re.split(r'[-.<>0-9]+',P[p]) if len(v:=np.array([a.index(c) for c in t if c in a],int))] for p in P}
rng=np.random.default_rng(421); B=20000
rows=[];cross=[];allpages=[]
for p,ws in sorted(W.items()):
 if not ws:continue
 x=np.concatenate(ws); n=len(x);wid=np.repeat(np.arange(len(ws)),list(map(len,ws)));b=np.repeat([w.sum()%2 for w in ws],list(map(len,ws)));l=np.repeat(list(map(len,ws)),list(map(len,ws)));j=np.concatenate([np.arange(len(w)) for w in ws]);e=(j>=5)&(x==np.roll(x,5));
 allpages.append((p,x))
 for i in range(11,n):rows.append([p,b[i],b[i-11],wid[i]==wid[i-11],e[i],e[i-11],l[i],j[i],(x[i]-x[i-11])%29,i])
for (p,x),(q,y) in zip(allpages,allpages[1:]):
 # written page boundary, no assumption about missing image 50; exclude non-adjacent page numbers
 if q!=p+1:continue
 for i in range(min(11,len(y))):cross.append([q,(y[i]-x[len(x)-11+i])%29])
r=np.array(rows); p,b,bs,same,e,es,l,j,d,i=r.T; cross=np.array(cross)
print('runes',sum(len(x) for _,x in allpages),'within page pairs',len(r),'cross page',len(cross))
for parity in range(2):
 for subset in ['all','within word','across words','even destination word','odd destination word','echo endpoint']:
  m=(p%2==parity)&{'all':np.ones(len(r),bool),'within word':same==1,'across words':same==0,'even destination word':b==0,'odd destination word':b==1,'echo endpoint':(e|es)==1}[subset]
  print('page parity',parity,subset,'N',m.sum(),'zero',sum(d[m]==0),'+15',sum(d[m]==15))
 for q in [0,15]:
  v=cross[cross[:,0]%2==parity,1];print('cross-page destination parity',parity,'shift',q,'N',len(v),'hits',sum(v==q),'binom p',binomtest(sum(v==q),len(v),1/29).pvalue)
# page-pair randomization: swap parity labels jointly on adjacent even/odd images, statistic rate odd-even.
counts=np.zeros((56,3),int)
for page in range(56):
 m=p==page;counts[page]=[m.sum(),sum(d[m]==0),sum(d[m]==15)]
pairs=np.array([k for k in range(0,56,2) if counts[k,0] and counts[k+1,0]])
c=counts[np.column_stack([pairs,pairs+1])];sel=rng.integers(0,2,(B,len(c)));ii=np.arange(len(c));even=c[ii,sel].sum(1);odd=c[ii,1-sel].sum(1)
for k in [1,2]:
 o=c[:,1].sum(0);v=c[:,0].sum(0);obs=o[k]/o[0]-v[k]/v[0];null=odd[:,k]/odd[:,0]-even[:,k]/even[:,0];print('paired-page swap shift', [0,0,15][k], 'pairs',len(c),'odd-even rate',obs,'two-sided p',(1+sum(abs(null)>=abs(obs)))/(B+1))
# Test added predictive power for word properties, fixed regularization, on both halves. Baseline page parity only; compare richer variants.
base=np.column_stack([p%2]); features={'word parity':np.column_stack([base,b,bs,b*(p%2),bs*(p%2)]),'same word':np.column_stack([base,same,same*(p%2)]),'lag5 echo':np.column_stack([base,e,es,e*(p%2),es*(p%2)]),'all word features':np.column_stack([base,b,bs,same,e,es,b*(p%2),bs*(p%2),same*(p%2),e*(p%2),es*(p%2),np.log(l),j/l])}
for shift in [0,15]:
 y=(d==shift).astype(int)
 for name,X in features.items():
  gains=[]
  for h in [0,1]:
   tr=(p>=27)==h;te=~tr
   def ll(F):
    model=LogisticRegression(C=.5,max_iter=1000).fit(F[tr],y[tr]);pred=model.predict_proba(F[te])[:,1];return np.sum(y[te]*np.log2(pred)+(1-y[te])*np.log2(1-pred))
   gains.append(ll(X)-ll(base))
  print('heldout gain bits shift',shift,name,np.round(gains,3),round(sum(gains),3))
# Shift15 on odd pages: check if tied to within-word echoes with fixed endpoint event; report association unadjusted.
for q in [0,15]:
 for parity in [0,1]:
  m=p%2==parity;flag=(e|es)==1;tab=np.array([[sum(m&flag&(d==q)),sum(m&flag&(d!=q))],[sum(m&~flag&(d==q)),sum(m&~flag&(d!=q))]])
  print('echo association',q,parity,tab.tolist(),fisher_exact(tab).pvalue)
for q in [0,15]:
 tab=[[sum((cross[:,0]%2==v)&(cross[:,1]==q)),sum((cross[:,0]%2==v)&(cross[:,1]!=q))] for v in [0,1]]
 print('cross-page parity contrast shift',q,tab,fisher_exact(tab).pvalue)
 # compare crossing and within-page rates separately for each page parity
 for v in [0,1]:
  m=p%2==v;c=cross[cross[:,0]%2==v,1]; tab=[[sum(d[m]==q),sum(d[m]!=q)],[sum(c==q),sum(c!=q)]]; print('within vs cross shift',q,'parity',v,tab,fisher_exact(tab).pvalue)
print('pooled within-page avoidance nominal one-sided binomial',binomtest(sum(d==0),len(d),1/29,alternative='less').pvalue)
