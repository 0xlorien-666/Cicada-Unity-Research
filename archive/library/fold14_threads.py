from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
meta={p['number']:(p,t,i) for i in range(7,18) for p,t,r in page_arrays(i)}
N=np.array([len(P[n]) for n in range(56)]); S=np.array([gp[P[n]].sum() for n in range(56)])
sec=np.array([meta[n][2] for n in range(56)])
# page centered fold, left-to-right offsets; contiguous matching blocks only
D=N[:14]-N[28:14:-1]; C=np.r_[0,np.cumsum(D)]
print('axis14 per-page length differences',D.tolist(),'cumulative',C.tolist())
for i in range(14):
 for j in range(i+1,15):
  if C[i]==C[j]:
   x=np.concatenate([P[k] for k in range(i,j)]); y=np.concatenate([P[k] for k in range(29-j,29-i)])[::-1]; u=int(gp[x].sum());v=int(gp[y].sum()); print('balanced',i,j-1,29-j,28-i,len(x),u,v,'delta',u-v,'indices',int((x+1).sum()),int((y+1).sum()),'phi',sp.totient(u),sp.totient(v),'direct',int(sum(x==y)))
# Compare all axes with fixed rules: length 1 or 2, disjoint matching blocks; within each art group
pairs=[]
for s in range(111):
 for n in (1,2):
  for i in range(56-n+1):
   j=s-i-n+1
   if j<i+n or j>56-n:continue
   if sec[i]!=sec[i+n-1] or sec[j]!=sec[j+n-1]:continue
   pairs.append((s,n,i,j))
# score max number of nonoverlapping matches via simple interval scheduling along left side
G=np.array(pairs); axis,k,i,j=G.T
order=np.lexsort((i,i+k,axis)); G=G[order]; axis,k,i,j=G.T
# precompute groups, max independent left blocks = greedy by ending
# vectors over trials, 10000
rr=np.random.default_rng(20261209); B=9999; arr=np.tile(N,(B+1,1))
for q in np.unique(sec):
 ix=np.flatnonzero(sec==q); arr[1:,ix]=N[ix][np.argsort(rr.random((B,len(ix))),axis=1)]
C2=np.c_[np.zeros(B+1,dtype=int),np.cumsum(arr,axis=1)]
eq=(C2[:,i+k]-C2[:,i])==(C2[:,j+k]-C2[:,j]); scores=np.zeros((B+1,111),int)
for ax in np.unique(axis):
 end=np.full(B+1,-1)
 for z in np.flatnonzero(axis==ax):
  ok=eq[:,z]&(i[z]>=end);scores[:,ax]+=ok;end[ok]=i[z]+k[z]
print('axis scores observed',[(a/2,int(v)) for a,v in enumerate(scores[0]) if v]); print('axis14 max disjoint',scores[0,28],'null fixed >=',sum(scores[1:,28]>=scores[0,28]),'any >=',sum(scores[1:].max(1)>=scores[0,28]),'B',B)
# independently compare all three matched groups under a fixed mapping learned on each other group
blocks=[]
for l,r,n in [(6,21,2),(9,18,2),(11,17,1)]:
 x=np.concatenate([P[k] for k in range(l,l+n)]);y=np.concatenate([P[k] for k in range(r,r+n)])[::-1];blocks.append((x,y))
# all affine substitutions for 29 runes, and simple difference channels
from scipy.optimize import linear_sum_assignment
maps=(np.arange(1,29)[:,None,None]*np.arange(29)[None,None,:]+np.arange(29)[None,:,None])%29; maps=maps.reshape(-1,29)
for b,(x,y) in enumerate(blocks):
 tr=[q for t,q in enumerate(blocks) if t!=b]; sc=sum((maps[:,a0]==b0).sum(1) for a0,b0 in tr);ix=sc.argmax(); print('heldout affine',b,'train',int(sc[ix]),'a,b',ix//29+1,ix%29,'test',int(sum(maps[ix,x]==y)),len(x))
 M=np.zeros((29,29),int)
 for a0,b0 in tr:np.add.at(M,(a0,b0),1)
 u,v=linear_sum_assignment(-M);print('heldout unrestricted',b,'train',M[u,v].sum(),'test',sum(v[x]==y))
 # compare difference residue counts, signed prime and quotient channel
 print('diff mod29 mode',collections.Counter((x-y)%29).most_common(4),'prime diff',collections.Counter((gp[x]-gp[y])%29).most_common(4))
# fixed 14-axis, compare opposite page artwork boundaries from exact transcription, position mapped in rune stream
for l,r,n in [(6,21,2),(9,18,2),(11,17,1)]:
 def bounds(start,n):
  off=0;res={}
  for p in range(start,start+n):
   t=meta[p][1]
   for m in re.finditer(r'<[^>]*>',t):
    if len(seq(m.group())):res[off+len(seq(t[:m.start()]))]=(p,m.group())
   off+=len(P[p])
  return res
 print('heading boundaries',l,r,bounds(l,n),bounds(r,n))
# new exact prime index arithmetic for folds, stationary axis etc
print('totals chosen disjoint',sum(len(x) for x,y in blocks),sum(int(gp[x].sum()) for x,y in blocks),sum(int(gp[y].sum()) for x,y in blocks))
print('axis14 all left/right length',N[:14].sum(),N[15:29].sum(),'sum',S[:14].sum(),S[15:29].sum())
# partial sums matches across aligned runes, all boundaries, totient vs exact, and local shifts
for b,(x,y) in enumerate(blocks):
 u=np.cumsum(gp[x]);v=np.cumsum(gp[y]);phiu=np.array([int(sp.totient(int(t))) for t in u]);phiv=np.array([int(sp.totient(int(t))) for t in v]);print('equal prefix sums',b,[(int(i+1),int(u[i])) for i in np.flatnonzero(u==v)],'equal phi',[(int(i+1),int(u[i]),int(v[i]),int(phiu[i])) for i in np.flatnonzero(phiu==phiv)])
