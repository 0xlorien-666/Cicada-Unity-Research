from pathlib import Path
import numpy as np, json, zipfile
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads(zipfile.ZipFile(R/'cicada_prefix_navigation_research.zip').read('cicada_plane_inputs.json'))
raw={int(k):np.array(v['indices']) for k,v in D.items()};key=ix('ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ');dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-key[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(key)])%29};sel=[1,8,12,14,15]
r,c=divmod(np.arange(729),27);h=np.array([0,1,-1])[(r+c)%3];Y=(x[None,:]+np.arange(29)[:,None]*h)%29
for a,b in [(0,0),(3,18),(4,2)]:
 j=((2*a-r)%27)*27+(2*b-c)%27;assert np.all((Y+Y[:,j])%29==(x+x[j])%29)
# Exact modular observability of the remaining parameter.
lines={}
for name,ids in [('row',[np.where(r==i)[0] for i in range(27)]),('column',[np.where(c==i)[0] for i in range(27)]),('diagonal r-c',[np.where((r-c)%27==i)[0] for i in range(27)]),('diagonal r+c',[np.where((r+c)%27==i)[0] for i in range(27)]),('cross',[np.where((r==a)|(c==b))[0] for a in range(27) for b in range(27)])]:
 ids=np.array(ids);s=h[ids].sum(1)%29;lines[name]=ids;print(name,'informative modular sums',np.count_nonzero(s),'of',len(s),'slope distribution',dict(Counter(s.tolist())))
# All 27 affine slopes: y = k*x+b on the torus, plus vertical.
print('informative affine line slopes',[(k,int(np.count_nonzero([h[(c-k*r)%27==b].sum()%29 for b in range(27)]))) for k in range(27)])
# 53 rune crosses: require exact GP and index checksum independently from plate edges.
C=lines['cross']; S=Y[:,C].sum(2); G=P[Y[:,C]].sum(2); pair=S*10000+G
corners=np.array([0,26,702,728]);print('corner cross indices, GP, ambiguity slope',[(divmod(i,27),int(S[0,i]),int(G[0,i]),int(h[C[i]].sum())) for i in corners]); print('all actual crosses unique dual checksum',len(np.unique(pair[0])))
# First and last 53 runes in each of five selected plates; no sliding window or target-based choice.
source=lambda z: [(p,side,w) for p in sel for side,w in [('first',z[p][:53]),('last',z[p][-53:])]]
for label,z in [('raw',raw),('decoded',dec)]:
 print('source',label)
 for p,side,w in source(z):
  s=int(w.sum());g=int(P[w].sum());q=s*10000+g
  match=np.argwhere(pair==q);cor=np.argwhere(pair[:,corners]==q);print(p,side,s,g,'corner matches (t,corner)',cor.tolist(),'all crosses matches (t, row,col)',[(int(t),*divmod(int(i),27)) for t,i in match], 'true matches',int(sum(match[:,0]==0)))
# Stronger two-channel constraint: 27 + 26 consecutive edge values versus row and remaining column, or vice versa.
# First or last 53 runes split in the natural order; both source order orientations allowed, compare all crosses.
rowids=lines['row'];colids=lines['column'];rs=Y[:,rowids].sum(2);rg=P[Y[:,rowids]].sum(2);cs=Y[:,colids].sum(2);cg=P[Y[:,colids]].sum(2)
rs=rs[:,r];rg=rg[:,r];cs=cs[:,c];cg=cg[:,c];
for label,z in [('raw',raw),('decoded',dec)]:
 hits=[]
 for p,side,w in source(z):
  for rev in [False,True]:
   w=w[::-1] if rev else w; s=int(w.sum());g=int(P[w].sum()); a=int(w[:27].sum());b=int(P[w[:27]].sum());
   for axis,ss,gg in [('row',rs,rg),('column',cs,cg)]:
    tt,ii=np.where((S==s)&(G==g)&(ss==a)&(gg==b));hits.extend((p,side,rev,axis,int(t),*divmod(int(i),27)) for t,i in zip(tt,ii))
 print('split 27+26 matches',label,hits)
# Null control preserving plate inventory, comparing all 29 candidates and all 729 crosses with same source edge rule.
rng=np.random.default_rng(53);N=5000
for label,z in [('raw',raw),('decoded',dec)]:
 lookup=set(pair.ravel());truth=set(pair[0]);cornerlookup=set(pair[:,corners].ravel());obs=np.array([sum(int(w.sum())*10000+int(P[w].sum()) in k for _,_,w in source(z)) for k in [lookup,truth,cornerlookup]])
 vals=[]
 for j in range(N):
  zz={p:rng.permutation(z[p]) for p in sel};v=[int(w.sum())*10000+int(P[w].sum()) for _,_,w in source(zz)];vals.append([sum(q in k for q in v) for k in [lookup,truth,cornerlookup]])
 vals=np.array(vals);print('controls',label,'observed matching edges all candidates, true, corners',obs.tolist(),'mean',vals.mean(0).tolist(),'upper tail',((1+(vals>=obs).sum(0))/(N+1)).tolist())
# A second independent boundary family, 27-rune edges vs 18 informative toroidal diagonals.
ids=lines['diagonal r+c'];inform=np.where(h[ids].sum(1)%29!=0)[0];ids=ids[inform];ss=Y[:,ids].sum(2);gg=P[Y[:,ids]].sum(2);pairs=ss*10000+gg
for label,z in [('raw',raw),('decoded',dec)]:
 hits=[]
 for p in sel:
  for side,w in [('first',z[p][:27]),('last',z[p][-27:])]:
   t,i=np.where(pairs==int(w.sum())*10000+int(P[w].sum()));hits.extend((p,side,int(a),int(inform[b])) for a,b in zip(t,i))
 print('27-rune source edge vs informative diagonal',label,'matches',hits,'true',sum(a[2]==0 for a in hits))
# Real spectral support of the signed null mask (not of modulo-reduced ciphertext).
f=np.fft.fft2(h.reshape(27,27));print('null mask Fourier support',[(int(a),int(b),round(float(abs(f[a,b])),6)) for a,b in np.argwhere(abs(f)>1e-8)])
print('phase class lengths, true modular sums, sensitivities',[(i,int(sum((r+c)%3==i)),int(x[(r+c)%3==i].sum()%29),int(h[(r+c)%3==i].sum()%29)) for i in range(3)])
# Check whether first/last 243 runes of the full selected LP1 provide a matching pair of distinct phase sums, permitting phase relabeling.
import itertools
for label,z in [('raw',raw),('decoded',dec)]:
 v=np.concatenate([z[p] for p in sel]);a,b=int(v[:243].sum()%29),int(v[-243:].sum()%29);cs=np.array([Y[:,(r+c)%3==i].sum(1)%29 for i in range(3)]).T
 hits=[(int(t),i,j) for i,j in itertools.permutations(range(3),2) for t in np.where((cs[:,i]==a)&(cs[:,j]==b))[0]]
 print('243 edge phase residues',label,a,b,'hits',hits)
