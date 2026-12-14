from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:(t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
for k in [6,7,21,22]:
 t,r=P[k];print('page',k,'lines',np.cumsum([len(seq(l)) for l in t.splitlines() if len(seq(l))]).tolist(),'sentences',np.cumsum([len(seq(l)) for l in t.split('.') if len(seq(l))]).tolist());
 if k==22:
  b=60;print('context', ''.join(a[i] for i in r[b-8:b])+'|'+''.join(a[i] for i in r[b:b+8]));print('word boundaries around 60',[(len(seq(t[:m.start()])),m.group()) for m in re.finditer(r'[-.\n<>]+',t) if abs(len(seq(t[:m.start()]))-60)<=8])
X=np.r_[P[6][1],P[7][1]];Y=np.r_[P[21][1],P[22][1]]
for label,v in [('X',X[:71]),('Y',Y[-71:]),('X rem',X[71:]),('Y rem',Y[:-71])]:
 s=int(gp[v].sum());print(label,len(v),s,sp.factorint(s),sp.totient(s),'index',v.sum()+len(v),'F',sum(v==0))
print('reflect 71 match',sum(X[:71]==Y[-71:][::-1]),'hist',np.minimum(np.bincount(X[:71],minlength=29),np.bincount(Y[-71:],minlength=29)).sum())
# fixed 71 prefixes/suffixes for all eligible individual pages (unique, no duplicate adjacent-pair counts).
hits=[];allv=[]
for p,(t,r) in P.items():
 if p>55 or len(r)<71:continue
 for name,v in [('prefix',r[:71]),('suffix',r[-71:])]:
  s=int(gp[v].sum());allv.append((p,name,s,int(sp.totient(s))))
  if sp.totient(s)==1440:hits.append((p,name,s))
print('book fixed 71 masks',len(allv),'phi1440',hits)
# Conditional on earlier chosen X, test fixed Y tail. No search across positions.
r=P[22][1];rng=np.random.default_rng(404);N=49999;v=gp[r];ids=np.flatnonzero(r!=0);in_tail=ids>=len(r)-71;f_tail=np.count_nonzero(r[-71:]==0)*2;S=np.array([rng.permutation(v[ids])[in_tail].sum()+f_tail for i in range(N)]);U=np.unique(S);phi=np.array([int(sp.totient(int(s))) for s in U]); ph=phi[np.searchsorted(U,S)];print('null fixed reflected suffix',N,'phi1440',sum(ph==1440),'sum3650',sum(S==3650),'mean',S.mean())
# test if 404 repeated length unusually rare vs shuffling page lengths, preserving section membership (nonblank lengths)
ls=np.array([len(P[p][1]) for p in range(56)]); obs=np.sum(ls[:-1]+ls[1:]==404);cnt=[]
groups=[[p["number"] for p,t,r in page_arrays(j)] for j in range(7,16)]
for i in range(19999):
 w=ls.copy()
 for ids in groups:
  w[ids]=rng.permutation(w[ids])
 cnt.append(np.sum(w[:-1]+w[1:]==404))
print('404 repeated length within section shuffle',obs,sum(np.array(cnt)>=obs),len(cnt),'mean',np.mean(cnt))
# Full 404 pair positionwise sum / difference, check 101 stride blocks and language index score; record objective only.
for label,v in [('plus',gp[X]+gp[Y]),('minus',gp[X]-gp[Y]),('reflect plus',gp[X]+gp[Y[::-1]]),('reflect minus',gp[X]-gp[Y[::-1]])]:
 print(label,'4 block sums',v.reshape(4,101).sum(1).tolist(),'4 stride sums',v.reshape(101,4).sum(0).tolist(),'sum',v.sum())
