from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import chi2_contingency
rng=np.random.default_rng(421)
# actual solved section clock and local boundary tests
print('SOLVED CLOCKS: known key, known interruptions, change clock boundaries only; exact rune matches')
for i in [1,5,16]:
 C=raw(i);P=decode(i);n=len(C);skip=set(d[i][1]['transformers'][0].get('interrupt_indices',[]));mask=np.array([j not in skip for j in range(n)]); T=d[i][1]['transformers'][0]; key=seq(T['key']) if i!=16 else ps[:n]-1
 boundaries={s:{0} for s in ['section','page','line','word','sentence','heading-start','heading-end']};off=0
 for p,t,r in page_arrays(i):
  boundaries['page'].add(off); count=off
  for k,ch in enumerate(t):
   if ch in a:count+=1
   if ch=='\n':boundaries['line'].add(count)
   if ch=='-':boundaries['word'].add(count)
   if ch=='.':boundaries['sentence'].add(count);boundaries['word'].add(count)
   if ch=='<':boundaries['heading-start'].add(count)
   if ch=='>':boundaries['heading-end'].add(count)
  off+=len(r)
 for name,b in boundaries.items():
  v=C.copy(); clock=0
  for j in range(n):
   if j in b:clock=0
   if mask[j]:v[j]=(C[j]-key[clock%len(key)])%29;clock+=1
  print(i,n,name,int(sum(v==P)),len(b))
 # learn the period/key from only the first 40 active positions and predict the rest, without reading archive key
 shift=(C-P)[mask]%29; train=shift[:40]; per=next((q for q in range(1,21) if np.array_equal(train[q:],train[:-q])),None)
 if per:print('learned periodicity',i,per,train[:per].tolist(),'holdout',sum(shift[40:]==np.resize(train[:per],len(shift))[40:]),len(shift)-40)
 # Is the known skip rule identifiable from plaintext with one fixed key and alternative initial phase? DP count
 ways={0:1}
 for j,(c,p) in enumerate(zip(C,P)):
  nxt=collections.defaultdict(int)
  for k,num in ways.items():
   if (c-key[k%len(key)])%29==p:nxt[k+1]+=num
   if c==p==0:nxt[k]+=num
  ways=nxt
 print('compatible interruption paths given key and plaintext',i,sum(ways.values()))
# Four-layer Klein fold of 58 pages, all orbits at fixed coordinates
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
L=np.array([len(P[i]) for i in range(58)]); S=np.array([gp[P[i]].sum() for i in range(58)]); I=np.array([P[i].sum() for i in range(58)])
O=np.array([[j,28-j,29+j,57-j] for j in range(14)])
print('FOUR LAYER ORBITS j, pages, lengths, primes, alternating contrast length')
for j,o in enumerate(O):print(j,o.tolist(),L[o].tolist(),S[o].tolist(),int(L[o]@np.array([1,-1,-1,1])))
print('CENTERS',L[[14,43]].tolist(),S[[14,43]].tolist())
# all three partitions, predeclared; exact balance within orbit and aggregate across two contiguous orbits
H=np.array([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])
def metrics(l):
 a=l[O]@H.T
 return np.array([(a==0).sum(), (a[:-1]+a[1:]==0).sum(), np.abs(a).min(), (a.sum(0)==0).sum()])
obs=metrics(L); G=[np.array([p['number'] for p,t,r in page_arrays(i)]) for i in range(7,18)]
N=9999; ns=[]
for _ in range(N):
 x=L.copy()
 for g in G:x[g]=rng.permutation(x[g])
 ns.append(metrics(x))
ns=np.array(ns);print('length orbit metrics',obs,'null means',ns.mean(0),'tail counts',np.sum(ns>=obs,axis=0))
for name,X in [('length',L),('prime',S),('index',I)]:
 c=X[O]@H.T; print(name,'contrast zeros',np.argwhere(c==0).tolist(),'two-orbit zeros',np.argwhere(c[:-1]+c[1:]==0).tolist(),'total contrast',c.sum(0).tolist())
# 4 layers predict page contents only where all equal length, compare geometry and simple relation to known alphabet.
print('equal length complete orbits',[(o.tolist(),L[o].tolist()) for o in O if len(set(L[o]))==1]);print('equal triple orbits',[(o.tolist(),L[o].tolist()) for o in O if max(collections.Counter(L[o]).values())>=3])
# runic counts of page 14 vs page43 under any of 29 shifts and affine slope across both halves or interleaved; holdout split.
x,y=P[14],P[43]; print('center data',len(x),len(y),gp[x].sum(),gp[y].sum())
# Check if one of 4 orientations (half/alternating x direction) has y1+y2 or difference predicting x via affine map. Train first 68, test remaining 69.
AA=np.arange(1,29); BB=np.arange(29); fits=[]
for mode in ['halves','interleaved']:
 u,v=(y[:len(x)],y[len(x):]) if mode=='halves' else (y[::2],y[1::2])
 if len(u)!=len(x) or len(v)!=len(x):continue
 for rev in [False,True]:
  for rev2 in [False,True]:
   U=u[::-1] if rev else u;V=v[::-1] if rev2 else v
   for sign in [-1,1]:
    w=(U+sign*V)%29
    for ar in AA:
     for b in BB:
      pred=(ar*w+b)%29;fits.append((sum(pred[:68]==x[:68]),sum(pred[68:]==x[68:]),mode,rev,rev2,sign,ar,b))
print('center best training',max(fits) if fits else None)
# avoid tie optimization on heldout: first max by training only
win=max(fits,key=lambda t:t[0]) if fits else None;print('fixed winner',win)
# Non-rune grids: extract separately, no assumption they count as runes.
T={p['number']:t for i in range(7,18) for p,t,r in page_arrays(i)}
rows=[]
for k in (50,51):
 rr=[line.split() for line in T[k].splitlines() if re.fullmatch(r'(?:[0-4][0-9A-Za-z]\s+){7}[0-4][0-9A-Za-z]\s*',line)]
 print('numeric grid',k,len(rr),[len(r) for r in rr]);rows+=rr
for order in ['0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz','0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ']:
 print('alphabet',order)
 for base in [58,60,62]:
  vals=np.array([[int(x[0])*base+order.index(x[1]) for x in row] for row in rows]);valid=np.all([order.index(x[1])<base for row in rows for x in row]);print('base',base,'valid',valid,'range',vals.min(),vals.max(),'sum',vals.sum(),'rows',vals.sum(1).tolist(),'cols',vals.sum(0).tolist(),'byte-fit',bool(vals.max()<256))
  if base==60 and order[10]=='A' and valid:
   b=vals.astype(np.uint8).ravel();print('byte histogram unique',len(set(b)), 'printable',sum((b>=32)&(b<=126)),'first16',b[:16].tolist(),'first/last table sum',vals[:13].sum(),vals[13:].sum())
   # fixed masks and all cyclic column shifts applied to the binary table, check for ASCII runs and known file headers, not claims of decipherment
   print('base60 row/column XOR',np.bitwise_xor.reduce(vals,axis=1).tolist(),np.bitwise_xor.reduce(vals,axis=0).tolist())
   zz=zipfile.ZipFile(Path(__file__).parent/'iddqd-master.zip');names=[n for n in zz.namelist() if n.rsplit('/',1)[-1].lower() in ('wisdom','folly')];print('binary entries',names)
   for n in names[:1]:
    w=np.frombuffer(zz.read(n),dtype=np.uint8);print('wisdom length',len(w));
    if len(w)>=len(b):
     q=np.lib.stride_tricks.sliding_window_view(w,len(b))^b; printable=((q>=32)&(q<=126)).sum(1);best=printable.argmax();print('wisdom XOR all offsets best printable',int(printable[best]),'offset',int(best),'of',len(b));hits=0
     for _ in range(999):
      q=np.lib.stride_tricks.sliding_window_view(w,len(b))^rng.permutation(b);hits+=(((q>=32)&(q<=126)).sum(1).max()>=printable[best])
     print('wisdom offset XOR null',hits,999)
order='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz';v=np.array([[int(x[0])*60+order.index(x[1]) for x in row] for row in rows]);N=9999;h=0;f=0
for _ in range(N):
 vv=rng.permutation(v.ravel()).reshape(v.shape);h+=np.any(vv.sum(1)==1229);f+=vv[19].sum()==1229
print('numeric row 1229 control all rows',h,N,'fixed row',f,N,'actual row',rows[19],v[19].tolist())
# Other explicit numeric grid page15
m=np.array([list(map(int,re.findall(r'\d+',l))) for l in T[15].splitlines() if re.fullmatch(r'[\d<>\s]+',l) and len(re.findall(r'\d+',l))==4]);print('p15 4x4',m.tolist(),'row sums',m.sum(1).tolist(),'column sums',m.sum(0).tolist(),'total',m.sum())
