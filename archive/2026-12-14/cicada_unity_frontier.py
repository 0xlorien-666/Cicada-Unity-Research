from pathlib import Path
import numpy as np,json,zipfile,collections,itertools
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads(zipfile.ZipFile(R/'cicada_prefix_navigation_research.zip').read('cicada_plane_inputs.json'))
raw={int(k):np.array(v['indices']) for k,v in D.items()};key=ix('ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ');dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-key[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(key)])%29};sel=[1,8,12,14,15]
r,c=divmod(np.arange(729),27);h=np.array([0,1,-1])[(r+c)%3];Y=(x[None,:]+np.arange(29)[:,None]*h)%29
for a,b in [(0,0),(3,18),(4,2)]:
 j=((2*a-r)%27)*27+(2*b-c)%27;assert np.all((Y+Y[:,j])%29==(x+x[j])%29)
print('null support',np.count_nonzero(h),'global modular sum',h.sum()%29,'page modular slopes', [int(h[a:b].sum()%29) for a,b in [(0,262),(262,528),(528,729)]])
v=Y[:,376:383];S=v.sum(1);G=P[v].sum(1);print('target candidates (t,index,GP)',list(zip(range(29),S.tolist(),G.tolist())));print('target individual checksums',np.where(S==111)[0].tolist(),np.where(G==419)[0].tolist())
for label,s in [('total index',Y.sum(1)),('total GP',P[Y].sum(1)),('total F',(Y==0).sum(1)),('target F',(v==0).sum(1))]:print(label,'oracle exact t',np.flatnonzero(s==s[0]).tolist())
print('page index oracle candidates', [np.flatnonzero(Y[:,a:b].sum(1)==x[a:b].sum()).tolist() for a,b in [(0,262),(262,528),(528,729)]])
# LP1 independent dictionaries of exact 7-rune checksum pairs, index only, GP only, with/without word boundaries.
cuts={0,729};n=0
for ch in ''.join(pages):
 if ch in A:n+=1
 elif ch in '-.':cuts.add(n)
words=[(a,b) for a,b in zip(sorted(cuts),sorted(cuts)[1:]) if b-a==7]; print('opening seven-rune word addresses',[(a+1,b) for a,b in words])
for label,zs in [('raw',raw),('decoded',dec)]:
 for bounded in [False,True]:
  loc=collections.defaultdict(list)
  for p in sel:
   z=zs[p];bs=set(D[str(p)]['boundaries'])
   for i in range(len(z)-6):
    if bounded and not(i in bs and i+7 in bs):continue
    a=z[i:i+7];loc[(int(a.sum()),int(P[a].sum()))].append((p,i+1,i+7))
  print('LP1 dictionary',label,'word bounded',bounded,'source windows',sum(map(len,loc.values())),'unique pairs',len(loc))
  for mode in ['both','index','GP']:
   d={q if mode=='both' else q[0 if mode=='index' else 1] for q in loc}; stats=[]
   for a,b in words:
    w=Y[:,a:b];s=w.sum(1);g=P[w].sum(1);cand=[i for i,(j,k) in enumerate(zip(s,g)) if ((int(j),int(k)) if mode=='both' else int(j if mode=='index' else k)) in d];stats.append((a+1,cand))
   target=next(c for a,c in stats if a==377); others=[c for a,c in stats if a!=377];print(mode,'target candidates',target,'other words true present',sum(0 in c for c in others),'unique correct',sum(c==[0] for c in others),'unique wrong',sum(len(c)==1 and c!=[0] for c in others),'mean candidate count',np.mean(list(map(len,others))))
   if mode=='both':print('target matches source',[(i,loc[(int(S[i]),int(G[i]))]) for i in target])
# Phase-only test on two actual 5x5 matrices. Compare demeaned normalized spectral powers and phase-shift alignment. Original finite spectra previously tested, this is cyclic phase in spatial coordinates.
ns={};exec((R/'cicada_complementary_spectra.py').read_text().split('# F29')[0],ns);M,N=ns['A'],ns['B']
def orients(t):return [np.rot90(u,k) for u in [t,np.fliplr(t)] for k in range(4)]
def unit(t):t=t-t.mean();return t/np.linalg.norm(t)
a=unit(M);b=unit(N);power=lambda x:np.abs(np.fft.fft2(x))**2/25
pa=power(a);best=[]
for k,q in enumerate(orients(b)):
 pb=power(q);dist=np.linalg.norm(pa-pb)
 for dy,dx in itertools.product(range(5),repeat=2):
  corr=float((a*np.roll(q,(dy,dx),(0,1))).sum());best.append((abs(corr),corr,k,dy,dx,dist))
print('phase-only 5x5 comparisons',len(best),'best abs correlation',max(best),'min spectral power distance',min(t[-1] for t in best));print('exact matching power',sum(t[-1]<1e-12 for t in best))
# Controls sampled from real linear subspace of half-turn symmetric magic squares, retaining each square's non-DC norm.
coords=list(itertools.product(range(5),repeat=2));pairs=sorted(set(min(i,24-i) for i in range(25)));B=np.zeros((25,len(pairs)))
for i in range(25):B[i,pairs.index(min(i,24-i))]=1
constraints=[]
for i in range(5):
 row=np.zeros((5,5));row[i,:]=1;constraints.append(row.ravel());col=np.zeros((5,5));col[:,i]=1;constraints.append(col.ravel())
constraints.extend([np.eye(5).ravel(),np.fliplr(np.eye(5)).ravel()]);L=np.array(constraints)@B;_,s,vh=np.linalg.svd(L,full_matrices=True);basis=B@vh[np.count_nonzero(s>1e-9):].T;print('magic zero-sum symmetry subspace dimension',basis.shape[1]);Q=np.linalg.qr(basis)[0];rng=np.random.default_rng(53)
# all shifted orientations of fixed A, compare against 10000 isotropic real controls in same symmetry subspace
AA=np.array([np.roll(t,(dy,dx),(0,1)).ravel() for t in orients(a) for dy,dx in itertools.product(range(5),repeat=2)])
Z=rng.normal(size=(10000,Q.shape[1]))@Q.T;Z/=np.linalg.norm(Z,axis=1)[:,None];scores=np.max(np.abs(Z@AA.T),axis=1);obs=max(best)[0];print('phase correlation null mean',scores.mean(),'tail',(1+sum(scores>=obs))/10001)
print('self-addressed windows: end equals index sum; length fixed to seven')
for label,zs in [('raw',raw),('decoded',dec)]:
 loc=collections.defaultdict(list);allhits=[]
 for p in sel:
  z=zs[p]
  for i in range(len(z)-6):
   w=z[i:i+7];s=int(w.sum());g=int(P[w].sum())
   if s==i+7:
    loc[(s,g)].append((p,i+1,i+7));allhits.append((p,i+1,i+7,s,g))
 print(label,'self addressed source windows',allhits)
 for a,b in words:
  w=Y[:,a:b];candidates=[(i,loc[(int(k),int(g))]) for i,(k,g) in enumerate(zip(w.sum(1),P[w].sum(1))) if (int(k),int(g)) in loc]
  if candidates:print('target' if a==376 else 'other',a+1,b,'candidate',candidates)
# exact source window compared with target and the shared-suffix predecessor
z=dec[12];w=z[104:111];print('source rune indices',w.tolist(),'target rune indices',x[376:383].tolist(),'same multiset',np.array_equal(np.sort(w),np.sort(x[376:383])))
# phase-only ambiguity in Fourier: magnitude invariant under circular shift; for half-turn-symmetric squares centred at same origin spectrum real, only +/- signs permitted.
# Assess whether the two same-size squares have proportional magnitudes even if individual signs can switch.
print('phase-only independent magnitude ratios (normalized)', [(i,j,round(float(np.sqrt(power(unit(N))[i,j]/pa[i,j])),5)) for i in [1,2] for j in [1,2,3,4] if pa[i,j]>1e-12])
# self-addressing as a post-hoc filter: preserve decoded plate inventories but permute rune order. How often a target correct checksum appears in any self-addressed 7-run window?
rng=np.random.default_rng(3301);trials=20000;target=np.array([111,419]);hits=0;hits_any=0;counts=[]
for k in range(trials):
 hh=False;hhany=False;count=0
 for p in sel:
  z=rng.permutation(dec[p]);w=np.lib.stride_tricks.sliding_window_view(z,7);s=w.sum(1);g=P[w].sum(1);q=(s==np.arange(7,len(z)+1));count+=q.sum();hh|=bool(np.any(q&(s==111)&(g==419)));hhany|=bool(np.any(q&np.isin(s*1000+g,S*1000+G)))
 hits+=hh;hits_any+=hhany;counts.append(count)
print('self-addressing null trials',trials,'correct candidate hit',hits,'any of 29 candidates hit',hits_any,'mean self addressed windows',np.mean(counts))
