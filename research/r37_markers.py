"""R37. Give the pinned liber_primus directory or a bundled pages JSON list."""
import hashlib, itertools, json, math, re, sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
if root.is_file():
    pages=json.loads(root.read_text())
else:
    pages=[]
    for i in range(7,18):
        path=next(root.glob(f"{i:03d}_*/section.json"))
        pages.extend(json.loads(path.read_text(encoding='utf8'))['pages'])
assert hashlib.sha256(json.dumps(pages,sort_keys=True).encode()).hexdigest()=='afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d'
ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def vals(t): return np.array([ab.index(c) for c in t if c in ab],dtype=int)
basis=np.array([[math.comb(i,k) for k in (2,3)]for i in range(7)])
def breaks(t):
    return [len(vals(t[:m.start()])) for m in re.finditer(r'-\n|\n-',t)]
allbreaks=[breaks(p['text']) for p in pages]
parts=[p['text'] for p in pages[33:40]]
off=np.r_[0,np.cumsum([len(vals(t)) for t in parts])]
raw=''.join(parts).replace('\n','')
x=vals(raw)
gp=np.array([n for n in range(2,110) if all(n%d for d in range(2,math.isqrt(n)+1))])
cuts=[len(vals(raw[:m.start()])) for m in re.finditer('<[1-5]>',raw)]
cuts.append(int(off[5])+len(vals(parts[5].split('<.>')[0])))
print('offsets',off,'cuts',cuts,'intervals',np.diff(cuts))
labels='F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split()
def read(y): return ' '.join(labels[j] for j in y)
def test(tag,k,d=1):
    q=k+d*np.arange(7)
    if min(q)<0 or max(q)>=len(x):
        print(tag,'out of section',k+1)
        return
    i=int(np.searchsorted(off,k,side='right')-1)
    a=q-off[i]+1
    pair=x[q]@basis
    join=any(min(a)<=r<max(a) for r in allbreaks[i+33])
    print(tag,i+33,a[0],a[-1],read(x[q]),pair,pair%91,join)
for j,r in [(5,99),(6,156)]:
    k=off[j]+r-1
    test('source',k)
    test('reflect189',off[j]+189-r,-1)
    test('reflect page',off[j+1]-r,-1)
    test('forward',k+189)
    test('back',k-189)
first,last=np.diff(cuts)[[0,-1]]
for i,r in [(5,first),(6,first+last)]:
    if r+6<=off[i+1]-off[i]:test('interval address',off[i]+r-1)
    else:print('interval address out of page',i+33,r)
print('double locations',np.where(x[1:]==x[:-1])[0]+1)
print('internal joins',[(int(i),read(x[i-1:i+1])) for i in cuts[1:-1]])
large=[0,91,*cuts,off[6]+119,len(x)]
for lo,hi in zip(large,large[1:]):
    y=x[lo:hi]
    print(int(lo+1),int(hi),len(y),len(y)%7,y.sum(),gp[y].sum(),gp[y].sum()%7)
# Exploratory phase control: sample one eligible line break on each page.
from collections import Counter
joints=np.array([off[j]+allbreaks[j+33][0] for j in range(7)])
def counts(n):
    return np.bincount(x[:n],minlength=29)
h=np.array([counts(j) for j in joints])
print('joins',joints,'F counts',h[:,0], 'deltas',np.diff(h[:,0]))
print('constant parity',[(labels[i],h[:,i].tolist()) for i in range(29) if len(set(h[:,i]%2))==1])
def mask(row):
    return sum(1<<i for i,n in enumerate(row) if n%2)
allbits=(1<<29)-1
for ordinary in (False,True):
    states=Counter({(allbits,allbits):1})
    odds=[]
    for j,t in enumerate(parts):
        ls=[len(vals(l))for l in t.splitlines()if len(vals(l))]
        ends=np.cumsum(ls)[:-1]
        if ordinary: # remove page-internal points already marked by periods or red numerals
            bad={len(vals(t[:m.start()])) for m in re.finditer(r'\.|<[1-5]>',t)}
            ends=[i for i in ends if i not in bad]
        ms=Counter(mask(counts(off[j]+n))for n in ends)
        odds.append((sum(v for k,v in ms.items()if k&1),len(ends)))
        after=Counter()
        for (a,b),c in states.items():
            for m,d in ms.items():after[(a&m,b&~m)]+=c*d
        states=after
    total=sum(states.values())
    print('exclude special',ordinary,odds,total)
    for name,fn in [('F odd',lambda a,b:a&1),('F constant',lambda a,b:(a|b)&1),('any odd',lambda a,b:a),('any constant',lambda a,b:a|b)]:
        success=sum(c for (a,b),c in states.items() if fn(a,b))
        print(name,success,success/total)
# Transfer to other single-join pages, resetting at semantic section starts.
outside=[]
for i,j in [(0,3),(3,8),(8,15),(15,23),(23,27),(27,33),(40,54),(54,56)]:
    n=0
    for p in range(i,j):
        v=vals(pages[p]['text'])
        if len(allbreaks[p])==1:
            outside.append((p,n+int(sum(v[:allbreaks[p][0]]==0))))
        n+=int(sum(v==0))
print('outside',outside,sum(n%2 for _,n in outside))
# Seven-column and repeat checks. Use circular offsets to preserve R01.
block=x[cuts[0]:cuts[-1]]
for step in [1,7]:
    eq=x==np.roll(x,-step)
    counts=np.convolve(np.r_[eq,eq[:len(block)-step-1]].astype(int),np.ones(len(block)-step,int),'valid')
    print("step",step,"observed",counts[cuts[0]],"rotations <= observed",sum(counts<=counts[cuts[0]]),len(counts))
print('cut phases',np.array(large)%7)
assert len(block)==553 and len(x)==1680
print('column totals',block.reshape(-1,7).sum(0))
if len(sys.argv)<3:
    sys.exit()
# Language model and decoder as in R31. Optional argument 2 is checkout root.
root=Path(sys.argv[2])/"liber_primus"
D={str(i):json.loads(next(root.glob(f"{i:03d}_*/section.json")).read_text(encoding="utf-8")) for i in [0,1,2,3,4,5,6,7,16,17]}
assert hashlib.sha256(json.dumps(D,sort_keys=True).encode()).hexdigest()=="eb1efad0417756536a0fd3a67974e9cb692f383606ac5388d27e5f2818f32da4"

def arr(t):return np.array([ab.index(c)for c in t if c in ab])
sol={}
for n in [0,1,2,3,4,5,6,16,17]:
 sec=D[str(n)]; a=arr(''.join(p['text']for p in sec['pages']))
 for f in sec['transformers']:
  if f['type']=='AtbashTransformer':a=28-a
  elif f['type']=='ShiftTransformer':a=(a+3)%29
  else:
   mask=~np.isin(np.arange(len(a)),f['interrupt_indices'])
   key=arr(f['key']) if 'key' in f else np.array([i-1 for i in range(2,1500) if all(i%j for j in range(2,math.isqrt(i)+1))])
   a[mask]=(a[mask]-np.resize(key,mask.sum()))%29
 sol[n]=a
ct=sum(np.bincount(a[:-1]*29+a[1:],minlength=841).reshape(29,29) for k,a in sol.items() if k<7)
f=(ct.sum(0)+1)/(ct.sum()+29);log=np.log((ct+8*f)/(ct.sum(1)[:,None]+8))
def score(y):return log[y[...,:-1],y[...,1:]].mean(-1)

def switch(y,symbol,phase,mode):
    result=y.copy()
    ends=np.r_[-1,np.flatnonzero(y==symbol),len(y)]
    for j,(a,b) in enumerate(zip(ends,ends[1:])):
        if j%2==phase:
            part=y[a+1:b]
            if mode=='reverse':
                result[a+1:b]=part[::-1]
            elif mode=='negate':
                result[a+1:b]=(-part)%29
            else:
                result[a+1:b]=(2*symbol-part)%29
    return result
print("reference",score(sol[16]),score(sol[17]),"raw",score(x))
for mode in ['reverse','negate','centered']:
    for phase in [1,0]:
        planted=switch(sol[17],0,phase,mode)
        assert np.array_equal(switch(planted,0,phase,mode),sol[17])
        scores=np.array([score(switch(x,k,phase,mode)) for k in range(29)])
        print(mode,phase,"F",scores[0],"best other",max(scores[1:]),"F rank",int(sum(scores>scores[0]))+1)
# Under uniform reassignment of four distinct joins among 1679 gaps.
nr=int(sum(x[1:]==x[:-1]))
print("no duplicate across four, fixed count reference",math.comb(len(x)-1-nr,4)/math.comb(len(x)-1,4))
print("within page F at join",[int(sum(vals(t)[:allbreaks[i+33][0]]==0)) for i,t in enumerate(parts)])
