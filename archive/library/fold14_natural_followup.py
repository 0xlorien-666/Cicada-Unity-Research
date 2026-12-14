from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; meta={p['number']:t for i in range(7,18) for p,t,r in page_arrays(i)}
V={n:gp[v] for n,v in P.items()}; T=[1031,1033,1229,1259,3299,3301]; rng=np.random.default_rng(14014)
for n,k,side in [(21,64,'prefix'),(18,21,'suffix'),(17,61,'prefix'),(11,212,'prefix')]:
 m=28-n; s=V[n][:k] if side=='prefix' else V[n][-k:]; t=V[m][-k:] if side=='prefix' else V[m][:k]; cut=k if side=='prefix' else len(V[n])-k; bd={len(seq(meta[n][:u.start()])) for u in re.finditer(r'[-.\n]+',meta[n])}; print('reflected endpoint',n,m,k,side,'boundary?',cut in bd,'sums',s.sum(),t.sum(),'phi',sp.totient(int(s.sum())),sp.totient(int(t.sum())),'pi',sp.primepi(int(s.sum())),sp.primepi(int(t.sum())),'index',np.searchsorted(gp,s).sum()+k,np.searchsorted(gp,t).sum()+k)
# natural endpoint hits of fixed targets across all unsolved pages, and pi targets from equal reflected prefixes.
H=[]; candidates=[]; pi_targets=[1031,1033,1229,1259,3299,3301]
for n in range(56):
 t=meta[n]; v=V[n]; c=np.r_[0,np.cumsum(v)]; bd=sorted({len(seq(t[:m.start()])) for m in re.finditer(r'[-.\n]+',t)}-{0,len(v)})
 for k in bd:
  for side,s,l in [('prefix',c[k],k),('suffix',c[-1]-c[k],len(v)-k)]:
   candidates.append((n,k,side,l))
   if s in T:H.append((n,side,l,int(s)))
print('natural endpoints',len(candidates),'hits',H)
# fixed fold blocks compare equal prefix and pi targets, any prefix/suffix.
for a0,b0,l in [(6,21,2),(9,18,2),(11,17,1)]:
 x=np.concatenate([V[n] for n in range(a0,a0+l)]);y=np.concatenate([V[n] for n in range(b0,b0+l)])[::-1]
 for side,u,v in [('forward',x,y),('reverse',x[::-1],y[::-1])]:
  c=np.cumsum(u);d=np.cumsum(v); print('equal',a0,b0,side,[(i+1,int(c[i]),int(sp.primepi(int(c[i])))) for i in np.flatnonzero(c==d)])
# count exact pi bin and compare to neighboring primes
p1259=int(sp.prime(1259));p1260=int(sp.prime(1260));print('pi1259 interval',p1259,p1260,'width',p1260-p1259)
# cross-book natural boundaries, count endpoint hits, simulate preserving page comp and F positions.
B=4999; C=np.zeros(B,int); C21=np.zeros(B,int); C18=np.zeros(B,int)
for n in range(56):
 v=V[n]; ids=np.flatnonzero(v!=2); w=np.tile(v,(B,1));w[:,ids]=v[ids][np.argsort(rng.random((B,len(ids))),axis=1)]; c=np.c_[np.zeros(B,dtype=int),np.cumsum(w,axis=1)]; bounds=sorted({k for p,k,side,l in candidates if p==n}); a=c[:,bounds];b=c[:,-1,None]-a;C+=np.isin(a,T).sum(1)+np.isin(b,T).sum(1)
 if n==21:C21=(c[:,64]==3299)
 if n==18:C18=(c[:,-1]-c[:,-22]==1229)
print('natural endpoint observed',len(H),'mean',C.mean(),'controls >=',sum(C>=len(H)),'B',B,'fixed p21',sum(C21),'fixed p18',sum(C18))
