from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
p,t,r=list(page_arrays(9))[5]
for label,q in [('A',r[17:38]),('B',r[38:45]),('C',r[45:68])]:
 s=int(gp[q].sum());n=len(q); print(label,n,s,'indices',q.tolist(),'primes',gp[q].tolist() if label=='B' else '', 'minus',s-n,sp.factorint(s-n),'plus',s+n,sp.factorint(s+n),'mod29',(s-n)%29)
# natural fragments defined as union of line-, sentence- and combined-boundary spans
rng=np.random.default_rng(2797)
for label,ids,plain in [('LP1 raw',range(7),False),('LP1 solved',range(7),True),('LP2 unsolved',range(7,16),False),('LP2 solved',[16,17],True)]:
 total=hit=window=whit=0;matches=[]; vals=[]; records=[]
 for i in ids:
  for p,t,r in page_arrays(i,plain):
   spans=set()
   for pat in [r'\n+',r'\.+',r'[.\n]+',r'[-.\n]+']:
    st=0
    for f in re.split(pat,t):
     l=len(seq(f))
     if l==7:spans.add(st)
     st+=l
   g=gp[r]
   if len(g)>=7:
    w=np.lib.stride_tricks.sliding_window_view(g,7).sum(1);window+=len(w);whit+=sum(w==279)
   if spans:
    idx=np.array(sorted(spans))[:,None]+np.arange(7); s=g[idx].sum(1);total+=len(s);hit+=sum(s==279);matches.extend((p['filename'],int(k)+1) for k,v in zip(sorted(spans),s) if v==279); records.append((g,idx))
 print(label,'natural',hit,total,matches,'all windows',whit,window)
 if label=='LP2 unsolved':
  N=10000; c=np.zeros(N,int)
  for g,idx in records:
   for k in range(N):c[k]+=sum(rng.permutation(g)[idx].sum(1)==279)
  print('shuffled natural fragments at least one',sum(c>0),N,'mean',c.mean())
# conditional central 7 after shuffling gap with the whole page, sample without replacement
p,t,r=list(page_arrays(9))[5]; g=gp[r]; N=100000
v=np.array([rng.choice(g,7,replace=False).sum() for _ in range(N)]); print('fixed gap sum probability',sum(v==279),N,'mean',v.mean())
print('phi 289',sp.totient(289),'prime index 17',sp.primepi(17),'phi prime 17',sp.totient(17))
