import numpy as np, json, zipfile
from pathlib import Path
from sympy import primerange
from scipy.stats import binomtest
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(s):return np.array([A.index(c) for c in s if c in A],int)
def text(s):return ''.join(p['text'] for p in D[s]['pages'])
P=np.array(list(primerange(2,50000))); G=P[:29]%29
# Independent plaintext frequency model from solved LP1 only; also uniform rune sensitivity.
def decode(s):
 x=seq(text(s))
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False; n=tr['type']
  if n=='AtbashTransformer':x=28-x
  elif n=='ShiftTransformer':x=(x+tr['shift'])%29
  elif n=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif n=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
 return x
freq=np.bincount(np.concatenate([decode(s) for s in range(7)]),minlength=29)+1
weights=freq/freq.sum(); diff=(G[:,None]-G[None,:])%29
LL=np.stack([np.log(29*np.bincount(diff.ravel(),weights=(w[:,None]*w[None,:]).ravel(),minlength=29)) for w in [weights,np.ones(29)/29]])
units={'U00':(7,0,729,13),'U03A':(8,0,119,16),'U03B':(8,119,812,3),'U06':(8,812,1145,11),'U08':(9,0,1729,12),'U15':(10,0,1903,9),'U23':(11,0,1021,16),'U27':(12,0,1433,19),'U33A':(13,0,91,10),'U33B':(13,91,1559,8),'U39':(13,1559,1680,3),'U40':(14,0,3008,8),'U54':(15,0,308,9)}
rng=np.random.default_rng(330112); B=10000
# Fixed, genuinely transferable predictions: single-centre mirror at H+2 period 50 and between-centre at H+27 period 80.
# Exclude source positions inside heading; never synthesize first difference.
def edges(n,h,period,phase,width,half):
 return np.array([(c-k-half,c+k) for c in range(phase-period,n+width,period) for k in range(0 if half else 1,width+(0 if half else 1)) if c-k-half>=h and c+k<n],int).reshape(-1,2)
def stat(d,e,shift):return LL[:,(d[e[:,1]]-d[e[:,0]]-shift)%29].sum(1)
def fixednull(d,e,shift,h):
 obs=stat(d,e,shift); q=np.tile(d,(B,1)); q[:,h:]=rng.permuted(q[:,h:],axis=1); w=LL[:,(q[:,e[:,1]]-q[:,e[:,0]]-shift)%29].sum(2); return obs,(1+(w>=obs[:,None]-1e-12).sum(1))/(B+1)
print('RADIX 80 dec -> hex',format(80,'X'),'50 dec -> hex',format(50,'X'))
for name,(s,a,b,h) in units.items():
 x=seq(text(s))[a:b];d=np.r_[0,np.diff(x)%29];out=[]
 for period,phase,width,half in [(50,h+2,25,0),(80,h+27,28,1)]:
  e=edges(len(x),h,period,phase,width,half); ob,p=fixednull(d,e,12,h);out.append((period,len(e),ob.round(3).tolist(),p.round(4).tolist()))
 print('TRANSFER',name,out)
# U40 weak mirror: compare frame50 vs80 and radix 0x50 = 80, keeping centre phase fixed H+2 and single-rune mirror width 25.
# Learn which period on first half; evaluate same period in last half, excluding crossing pairs.
s,a,b,h=units['U40'];d=np.r_[0,np.diff(seq(text(s))[a:b])%29];mid=len(d)//2
periods=[25,28,50,80,100,128]; es=[edges(len(d),h,p,h+2, min(25,p//2),0) for p in periods]
train=[e[e[:,1]<mid] for e in es]; test=[e[e[:,0]>=mid] for e in es]
# normalized score per pair to prevent unequal widths dominating; fixed known +12.
def arrscore(q,ee):return np.stack([LL[0,(q[:,e[:,1]]-q[:,e[:,0]]-12)%29].mean(1) for e in ee],axis=1)
tr=arrscore(d[None],train)[0]; te=arrscore(d[None],test)[0];k=tr.argmax();print('U40 period family',list(zip(periods,tr.round(5),te.round(5))),'chosen',periods[k]);q=np.tile(d,(B,1));q[:,h:mid]=rng.permuted(q[:,h:mid],axis=1);q[:,mid:]=rng.permuted(q[:,mid:],axis=1);tt=arrscore(q,train).argmax(1);v=arrscore(q,test)[np.arange(B),tt];print('U40 heldout conditional p', (1+sum(v>=te[k]))/(B+1))
# Hollow mirror k=25 shares endpoint with next mirror. Exact chaining predicts +24 at lag100, not at every lag100 position.
s,a,b,h=units['U54'];d=np.r_[0,np.diff(seq(text(s))[a:b])%29];e=np.array([(i,i+100) for i in range(36,len(d)-100,50)]);o,p=fixednull(d,e,24,h);print('Hollow chained mirror +24 lag100',e.tolist(), 'diffs',((d[e[:,1]]-d[e[:,0]])%29).tolist(),'LL',o,'p',p)
# U33B+U39: independently predicted algebraic closure. If X_R-X_L=15 and X_R-X_Q=24, then X_Q-X_L=-9=20.
# Use fixed 80-frame mirror reported centre79 and fixed 28-delay, no fit. Separate closure edges where Q and L coincide (none for even mirror width).
s,a,b,h=units['U33B'];d=np.r_[0,np.diff(seq(text(s))[a:b])%29];e=edges(len(d),h,80,79,28,1);l,r=e.T;q=r-28;ee=np.c_[l,q];mask=q>=h;ee=ee[mask];ob,p=fixednull(d,ee,20,h);print('U33B predicted composed relation 20',len(ee),'LL',ob,'p',p)
# Evaluate closure relation in independent frames by phase halves; compare direct mirror and delay on same triples.
for name,ed,sh in [('mirror',e,15),('delay',np.c_[q,r],24),('closure',ee,20)]:
 ed=ed[(ed[:,0]>=h)&(ed[:,1]>=h)];m=ed.max(1)<len(d)//2;print('U33B',name,'first',len(ed[m]),stat(d,ed[m],sh),'second',len(ed[~m]),stat(d,ed[~m],sh))
# U40: phase chosen without looking at late half; same fixed 50-frame model, no refit of shift.
s,a,b,h=units['U40'];d=np.r_[0,np.diff(seq(text(s))[a:b])%29];mid=len(d)//2
es=[edges(len(d),h,50,ph,25,0) for ph in range(50)];train=[e[e[:,1]<mid] for e in es];test=[e[e[:,0]>=mid] for e in es]
tr=arrscore(d[None],train)[0];te=arrscore(d[None],test)[0];p0=h+2;print('U40 fixed phase',p0,'ranks early late all',1+sum(tr>tr[p0]),1+sum(te>te[p0]),1+sum(arrscore(d[None],es)[0]>arrscore(d[None],es)[0,p0]),'best early late',tr.argmax(),te.argmax())
for label,e in [('early',train[p0]),('late',test[p0])]:
 ob,p=fixednull(d,e,12,h);print('U40 fixed phase',label,'pairs',len(e),'LL',ob,'p',p)
# Non-overlapping 50-rune frame scores; explicitly omit shared endpoints (k25).
e=edges(len(d),h,50,p0,24,0);c=(e[:,0]+e[:,1])//2; ss=np.array([stat(d,e[c==i],12)[0] for i in np.unique(c)]);print('U40 nonoverlap frames',len(ss),'positive',sum(ss>0),'first half positive',sum(ss[:len(ss)//2]>0),'second half positive',sum(ss[len(ss)//2:]>0))
