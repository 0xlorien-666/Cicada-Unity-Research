from pathlib import Path
import numpy as np
from sympy import factorint, isprime, primepi
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
pages={p['number']:p['text'] for i in range(7,18) for p in D[i]['pages']}
book=np.concatenate([seq(pages[i]) for i in range(56)])
h=np.r_[seq(pages[54]),seq(pages[55])]; N=8671;s=book[848:9519];a=np.arange(N);g=np.gcd(a,N);units=a[g==1]; u,v,w=units%13,units%23,units%29
print('gcd strata',[(int(j),int((g==j).sum())) for j in np.unique(g)])
print('nonunit count',N-len(units),'prime?',isprime(N-len(units)), 'prime index',primepi(N-len(units)))
layouts={'ascending':units.reshape(308,24)}
for label,row,col in [('fold23',(np.minimum(v,23-v)-1)*28+w-1,(u-1)*2+(v>11)),('fold29',(np.minimum(w,29-w)-1)*22+v-1,(u-1)*2+(w>14))]:
 M=np.empty((308,24),int);M[row,col]=units;assert np.array_equal(np.sort(M.ravel()),units);layouts[label]=M
ordinary=np.setdiff1d(np.arange(29),E);rank=np.full(29,-1);rank[ordinary]=np.arange(24);print('ordinary rank list',ordinary.tolist())
# 48 fixed models, no fitted alphabet. Four row/column orientations, two origins, three layouts, two value selectors (96). Separate ordinary-only selection below.
rng=np.random.default_rng(7392308); B=5000
q=np.tile(h,(B+1,1))
for l,r in [(0,232),(232,308)]:
 ids=np.where(~np.isin(h[l:r],E))[0]+l;q[1:,ids]=rng.permuted(q[1:,ids],axis=1)
# Test all ordinary runes with 2 ranking conventions; exceptions are not decoded, no invented assignment.
rank2=np.full(29,-1);rank2[ordinary[np.argsort(gp[ordinary]%29,kind='stable')]]=np.arange(24)
idx=np.arange(308); good=~np.isin(h,E);train=(idx[:-1]<231)&good[:-1]&good[1:];test=(idx[:-1]>=232)&good[:-1]&good[1:];print('ordinary positions',good.sum(),'eligible training/test bigrams',train.sum(),test.sum())
results=[];names=[]; equality=[]
for name,M in layouts.items():
 for origin in [0,1]:
  for rv in [False,True]:
   for cv in [False,True]:
    X=s[(M[::(-1 if rv else 1),::(-1 if cv else 1)]-origin)%N]
    for key,R in [('index rank',rank),('GP residue rank',rank2)]:
     y=X[idx[None,:],R[q]]
     ll=L[y[:,:-1],y[:,1:]]
     results.append(np.stack([ll[:,train].mean(1),ll[:,test].mean(1)],1));names.append((name,origin,rv,cv,key));equality.append(np.sum((y==q)&good,1))
res=np.stack(results,1);eq=np.stack(equality,1);sel=res[:,:,0].argmax(1);held=res[np.arange(B+1),sel,1];j=sel[0];print('selector models',len(names),'training winner',names[j],'training/test score',res[0,j].tolist(),'heldout refit p',(1+sum(held[1:]>=held[0]))/(B+1),'heldout null mean',held[1:].mean());print('max equality',eq[0].max(),'family p',(1+sum(eq[1:].max(1)>=eq[0].max()))/(B+1));print('solved controls bigram scores',score(decode(16)),score(decode(17)))
# Complement: address strata (one-based & zero-based), check rune histograms and separators, preserving the physical page assignment of each address.
seps=[];pids=[]
for i in range(56):
 t=pages[i];last=-1;v=[]
 for c in t:
  if c in A:v.append(False);last+=1
  elif c in '-.' and last>=0:v[last]=True
 seps.extend(v);pids.extend([i]*len(v))
sep=np.array(seps)[848:9519];pids=np.array(pids)[848:9519];assert len(sep)==N
# Fixed 3 features: F, ordinary/exceptional, visible word/clause separator after position. Include zero origin and one origin (6 tests).
feat=np.stack([s==0,np.isin(s,E),sep],1).astype(int)
mask=np.stack([np.gcd(a+o,N)>1 for o in [0,1]],1).astype(int)
obs=mask.T@feat; print('observed nonunit count matrix rows origins, cols F exceptions separator',obs.tolist());print('whole span feature counts',feat.sum(0).tolist())
null=np.empty((B,2,3));pg=[np.flatnonzero(pids==p) for p in np.unique(pids)]
# Rotating each page's feature stream retains local clustering and exact inventories.
for start in range(0,B,100):
 b=min(100,B-start);v=np.zeros((b,2,3),int)
 for ix in pg:
  sh=rng.integers(0,len(ix),b);ff=feat[ix[(np.arange(len(ix))[None,:]+sh[:,None])%len(ix)]]
  v+=np.einsum('ij,bik->bjk',mask[ix],ff)
 null[start:start+b]=v
mu=null.mean(0);sd=null.std(0);z=(obs-mu)/sd;zz=(null-mu)/sd;print('null mean',mu.tolist(),'z',z.tolist(),'family p',(1+sum(np.max(abs(zz),axis=(1,2))>=abs(z).max()))/(B+1))
print('strata features origin 0')
for j in np.unique(g):print(int(j),int((g==j).sum()),feat[g==j].sum(0).tolist())
# Natural extension: 12 nonzero mod-13 values * 2 signs = 24;
# restore u=0 to give exactly two boundary symbols for every folded row.
non=a[(a%13==0)&(a%23!=0)&(a%29!=0)]; assert len(non)==616
u,v,w=non%13,non%23,non%29
out=[];labs=[];split=[]
for label,row,col in [('fold23',(np.minimum(v,23-v)-1)*28+w-1,(v>11)),('fold29',(np.minimum(w,29-w)-1)*22+v-1,(w>14))]:
 M=np.empty((308,2),int);M[row,col.astype(int)]=non;assert np.array_equal(np.sort(M.ravel()),non)
 for origin in [0,1]:
  x,y=s[(M-origin)%N].T
  for label2,pred in [('left',x),('right',y),('sum',(x+y)%29),('difference',(y-x)%29),('reverse difference',(x-y)%29),('prime sum',(gp[x]+gp[y])%29),('XOR',(x^y)%29)]:
   out.append((q==pred).sum(1));labs.append((label,origin,label2))
   split.append(np.stack([(q[:,:232]==pred[:232]).sum(1),(q[:,232:]==pred[232:]).sum(1)],1))
out=np.stack(out,1);j=out[0].argmax();print('boundary pair models',len(labs),'best',labs[j],out[0,j],'null mean',out[1:,j].mean(),'family p',(1+sum(out[1:].max(1)>=out[0,j]))/(B+1))
r=np.stack(split,1);best=r[:,:,0].argmax(1);hold=r[np.arange(B+1),best,1];print('boundary training winner',labs[best[0]],r[0,best[0]].tolist(),'heldout refit p',(1+sum(hold[1:]>=hold[0]))/(B+1),'null mean',hold[1:].mean());print('full winner split',r[0,j].tolist())
print('page55 exploratory max',r[0,:,1].max(),'family p',(1+sum(r[1:,:,1].max(1)>=r[0,:,1].max()))/(B+1),'winner null mean',r[1:,j,1].mean(),'winner unadjusted p',(1+sum(r[1:,j,1]>=r[0,j,1]))/(B+1)); print('full winner matching addresses',end=' ')
v,w=non%23,non%29;M=np.empty((308,2),int);M[(np.minimum(v,23-v)-1)*28+w-1,(v>11).astype(int)]=non
match=np.flatnonzero(s[M[:,1]]==h);print((match+1).tolist());print('page55 matched source addresses zero-based global',(M[match[match>=232],1]+848).tolist())
