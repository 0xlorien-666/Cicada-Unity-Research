import zipfile,json,re,collections,itertools
import numpy as np
from sympy import prime,isprime
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); ns=sorted(x for x in z.namelist() if x.endswith('section.json'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array([int(prime(i+1)) for i in range(29)]);seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
P={p['number']:p['text'] for n in ns[7:] for p in json.loads(z.read(n))['pages']}; W={i:[seq(w) for w in re.findall('['+a+']+',t.replace('\n',''))] for i,t in P.items()}; S={i:collections.Counter(int(gp[w].sum()) for w in ws) for i,ws in W.items()}; inv=collections.defaultdict(set)
for i,s in S.items():
 for v in s: inv[v].add(i)
print('Rune totals unsolved',sum(len(seq(P[i])) for i in range(56)), 'unsolved image pages',56,'nonempty',sum(bool(len(seq(P[i]))) for i in range(56)))
for v in (251,257,449,503):
 p=sorted(inv[v]); print('word sum',v,'pages',p,'n',len(p),'words',sum(S[i][v] for i in p),'possible undirected edges',len(p)*(len(p)-1)//2)
print('All prime sums appearing on >=2 LP2 pages',sum(isprime(v) and len(p)>=2 for v,p in inv.items()))
print('All sums appearing on >=2 pages',sum(len(p)>=2 for p in inv.values()))
print('All prime sums appearing on >=9 pages',sum(isprime(v) and len(p)>=9 for v,p in inv.items()))
print('Prime sums with most page coverage',sorted([(len(p),v) for v,p in inv.items() if isprime(v)],reverse=True)[:15])
print('All pair edges via any of four selected values',len(set().union(*[set(itertools.combinations(sorted(inv[v]),2)) for v in (251,257,449,503)])))
# section lengths and Parable means: fixed source formula, all distinct pairs, check uniqueness
L=[sum(len(seq(p['text'])) for p in json.loads(z.read(n))['pages']) for n in ns[7:16]]; names=['Cross','Spirals','Roots','Mobius','Mayfly','Wing','Cuneiform','Branches','Hollow']; para=[int(gp[seq(t)].sum()) for t in P[57].replace('\n','').split('>')[1].split('.') if len(seq(t))];print('section lengths',list(zip(names,L)),'Parable clause sums',para)
for v in para:
 print('clause',v,'section pair mean',[(names[i],names[j]) for i,j in itertools.combinations(range(9),2) if L[i]+L[j]==2*v])
print('clause pair means matching section lengths',[(i,j,names[L.index((v+w)//2)]) for (i,v),(j,w) in itertools.combinations(enumerate(para),2) if (v+w)%2==0 and (v+w)//2 in L])
# New handoff model: 119 marker offset + 299 rows x 29: column address determined by actual page endpoints (not Hollow values).
# inspect alignment of all page boundaries in span with row/column coordinate. 
book=np.concatenate([seq(P[i]) for i in range(56)]); starts=np.cumsum([0]+[len(seq(P[i])) for i in range(56)]); off=848; end=9519
for i,s in enumerate(starts):
 if off<=s<=end:print('boundary',i,'offset',int(s-off),'row,column',divmod(int(s-off),29),'CRT13,23,29',tuple(int((s-off)%m) for m in (13,23,29)))
# quantify unique route by pairing exact sums and word count: no inference of direction
print('page29 46 totals',int(gp[seq(P[29])].sum()),int(gp[seq(P[46])].sum()))
print('page total values repeated',[(k,v) for k,v in collections.Counter(int(gp[seq(P[i])].sum()) for i in range(56)).items() if v>1])
# exact section boundary at 95 rows; compare all heading starts as candidate origins
headings=[]
for i,t in P.items():
 if i>=56:continue
 for m in re.finditer(r'<([^>]*)>',t):
  n=len(seq(m.group(1)))
  if n:headings.append((i,int(starts[i]+len(seq(t[:m.start()]))),n))
print('headings',headings)
plen=len(seq(P[57])); secstarts={int(starts[i]):i for i in (0,3,8,15,23,27,33,40,54,56)}
print('Parable length',plen,'step',plen*29)
print('all heading origins plus or minus Parable length times 29 hitting section start',[(i,s,n,sgn,secstarts[s+sgn*plen*29]) for i,s,n in headings for sgn in (-1,1) if s+sgn*plen*29 in secstarts]);print('span split at page15',int(starts[15]-off),int(end-starts[15]),'rows',(int(starts[15]-off)//29,int(end-starts[15])//29))
# Do the two pieces actually resemble the Parable / Hollow prefix through fixed row reductions?
h=np.r_[seq(P[54])[9:],seq(P[55])]; m=book[off:end].reshape(299,29); par=seq(P[57]); rng=np.random.default_rng(3301)
# fixed first 95 rows vs Parable and Hollow prefix, common reductions and one column per rune (Hollow addresses)
red=np.array([m.sum(1)%29,gp[m].sum(1)%29,np.bitwise_xor.reduce(m,axis=1)%29,m[np.arange(299),h]])[:,:plen]
obs=(red==par).sum(1);sim=par[np.argsort(rng.random((20000,len(par))),axis=1)]; scores=(sim[:,None,:]==red).sum(2); print('Parable first95 row reductions [index sum, prime sum, XOR, Hollow selector]',obs.tolist(),'expected',scores.mean(0).tolist(),'max null',float((scores.max(1)>=obs.max()).mean()))
