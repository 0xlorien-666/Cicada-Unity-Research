from pathlib import Path
from itertools import product
from collections import Counter
import ast
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
core=ast.parse(z.read('cicada_tools-main/core.py').decode()); cls=next(n for n in core.body if isinstance(n,ast.ClassDef) and n.name=='RuneUtils'); latin=ast.literal_eval(next(n.value for n in cls.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='_LATIN' for t in n.targets)))
idx={v:i for i,v in enumerate(latin) if len(v)==1}; multi=[i for i,v in enumerate(latin) if len(v)==2]
# Three options per double-letter rune: retain, select first, select second.
options={i:[int(gp[i]),int(gp[idx[latin[i][0]]]),int(gp[idx[latin[i][1]]])] for i in multi}
print('choices (intact, first, last)',[(latin[i],options[i]) for i in multi])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]).reshape(6,7,39)
G=lambda p,c:X[N.index(p),:,np.array(c)-1].ravel()
frags=[(f'p{p} c{c}',G(p,[c])) for p,c in [(17,6),(25,22),(41,10),(11,15),(11,35),(25,20)]]
frags += [('p25 A',G(25,[4,17,30])),('p11 B',G(11,[20,21,22]))]
frags += [(f'p44 row {r+1}',X[5,r,[3,16,29]]) for r in [1,2,3]]
# Per occurrence choices (not globally consistent), count exact sums via enumeration.
for name,r in frags:
 target=int(gp[r].sum()); opts=[options.get(i,[int(gp[i])]) for i in r]; counts=Counter(map(sum,product(*opts))); valid=[v for v in product(*opts) if sum(v)==target]; domains=[sorted(set(v[j] for v in valid)) for j in range(len(r))];print(name,'digraphs',[(j+1,latin[i]) for j,i in enumerate(r) if i in multi],'target',target,'all',sum(counts.values()),'exact',counts[target],'only components',sum(1 for v in product(*[o[1:] if len(o)>1 else o for o in opts]) if sum(v)==target),'domains',[(j+1,latin[i],domains[j]) for j,i in enumerate(r) if i in multi])
# Global choice: each double rune uses the same interpretation everywhere.
V=np.tile(gp,(3**7,1)); choices=np.array(list(product(range(3),repeat=7)))
for j,i in enumerate(multi):V[:,i]=np.array(options[i])[choices[:,j]]
M=np.array([np.bincount(r,minlength=29) for _,r in frags]); S=V@M.T; T=M@gp
for label,mask in [('three 279 equality',(S[:,0]==S[:,1])&(S[:,1]==S[:,2])),('also 421 equality',(S[:,0]==S[:,1])&(S[:,1]==S[:,2])&(S[:,4]==S[:,5])),('all six column sums exact',np.all(S[:,:6]==T[:6],axis=1)),('all eleven sums exact',np.all(S==T,axis=1))]:
 print('global',label,'survivors',mask.sum(),'nonidentity',sum(mask&np.any(choices!=0,axis=1)),'allowed per rune',[(latin[i],sorted(set(choices[mask,j]))) for j,i in enumerate(multi)])
# Positive control: solved Parable, periods, use same per-occurrence choices.
for p,t,r in page_arrays(17,True):
 for j,f in enumerate(re.split(r'\.+',t)):
  r=seq(f)
  if not len(r):continue
  target=int(gp[r].sum()); opts=[options.get(i,[int(gp[i])]) for i in r]; c=Counter(map(sum,product(*opts)));print('parable',j+1,'length',len(r),'sum',target,'digraph count',sum(i in multi for i in r),'exact choices',c[target],'total',sum(c.values()))
# Ordered vs commutative information.
for i in multi:
 x,y=[idx[c] for c in latin[i]];print('ordered',latin[i],x,y,'base29',29*x+y,'diff',(x-y)%29,'prime diff',(int(gp[x])-int(gp[y]))%29)
