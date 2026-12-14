from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import permutations,product
pages={p['number']:(p,t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
for i in [0,1,2]:
 p,t,r=pages[i]; n=len(r); s=int(gp[r].sum());print('Cross page',i,'n',n,'sum',s,'sum-count',s-n,'fact',sp.factorint(s-n),'F',int(sum(r==0)))
R=raw(7);print('Cross total',len(R),int(gp[R].sum()),'factors',sp.factorint(int(gp[R].sum())))
A,B,C=np.split(pages[13][2][17:68],[21,28]);X=np.r_[A,B,C];Y=pages[53][2][-51:];print('gap indices',B.tolist(),'gap primes',gp[B].tolist())
N=51; ii=np.arange(N); m=(5*np.array([pow(i,17,29) for i in range(29)])+21)%29
out=[]; labels=[]
for ix in [ii,26*ii%N,ii[::-1]]:
 for name,x in [('raw',X),('power',m[X])]:
  for kname,k in [('index',B),('prime',gp[B]%29),('totient',(gp[B]-1)%29)]:
   for rev in [False,True]:
    for phase in range(7):
     key=np.resize(np.roll(k[::-1] if rev else k,phase),N)
     for sign in [-1,1]:
      out.append((x[ix]+sign*key)%29);labels.append((int(ix[1]),name,kname,rev,phase,sign))
V=np.array(out); hits=(V==Y).sum(1); best=hits.argmax();print('gap key tests',len(V),'unique',len(np.unique(V,axis=0)),'best',hits[best],labels[best]); rng=np.random.default_rng(135300);ctrl=np.array([(V==rng.permutation(Y)).sum(1).max() for _ in range(9999)]);print('gap controls',int(sum(ctrl>=hits[best])),'of',len(ctrl))
print('Cross 243 blocks',[(len(q),int(gp[q].sum()),int(q.sum()),int(sum(q==0))) for q in np.split(R,3)])
orders=[]; onames=[]
for perm in permutations(range(3)):
 for rev in product([False,True],repeat=3):
  idx=np.arange(729).reshape(9,9,9).transpose(perm)[tuple(slice(None,None,-1 if v else 1) for v in rev)].ravel();orders.append(idx);onames.append((perm,rev))
for k in [-1,1]:
 for j in [-1,1]:
  for trans in [False,True]:
   a27=np.arange(729).reshape(27,27)[::k,::j];orders.append((a27.T if trans else a27).ravel());onames.append(('square',k,j,trans))
O=np.array(orders); counts=np.ones((29,29));
for i in solved:
 r=decode(i); np.add.at(counts,(r[:-1],r[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True));
def score(v):return log[v[...,:-1],v[...,1:]].mean(-1)
maps=np.array([(sg*np.arange(29)+shift)%29 for sg in [1,-1] for shift in range(29)]); V=maps[:,R[O]]; S=score(V); b,j=np.unravel_index(S.argmax(),S.shape);print('Cross geometrical search',len(O)*len(maps),'best',float(S[b,j]),'raw',float(score(R)),'map',b,'order',onames[j]);
null=[]
for _ in range(99):
 rr=rng.permutation(R);null.append(score(maps[:,rr[O]]).max())
print('Cross randomized',int(sum(np.array(null)>=S[b,j])),'of',len(null),'solved reference',float(score(decode(17))))
# Central cross, row-major square, remove one opposing pair at a time.
idx=np.arange(729).reshape(27,27); arms=[idx[13,:13],idx[:13,13],idx[13,14:],idx[14:,13]]; c=idx[13,13]; cross=np.r_[*arms,c]; total=int(gp[R[cross]].sum()); pairs=[(i,728-i) for i in cross if i<364]; reduced=[total-int(gp[R[list(pair)]].sum()) for pair in pairs]; print('central cross arms',[(len(t),int(gp[R[t]].sum())) for t in arms],'center',int(gp[R[c]]),'total',total,'51-rune range',min(reduced),max(reduced),'target matches',sum(v==2262 for v in reduced));print('diagonal cross sum',int(gp[R[np.r_[np.diag(idx),np.diag(np.fliplr(idx))[:13],np.diag(np.fliplr(idx))[14:]]]].sum()))
