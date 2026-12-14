import numpy as np, zipfile,json
from sympy import primerange, factorint, primepi,isprime
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); raw=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); exc=np.array([0,1,12,17,28]); old=np.array([6,7,9,22,25]); g=raw.reshape(14,22); core=g[3:-3,3:-3].ravel()[::-1];r,c=np.indices(g.shape); ring=np.minimum.reduce([r,13-r,c,21-c]); v=g[ring==5]; print('sixth ring raw index row major',v,'GP',gp[v], 'sum',gp[v].sum());print('exception coordinate (one-based)',np.argwhere((ring==5)&(g==12))+1)
print('factors of key totals',[(n,factorint(n),int(primepi(n))) for n in [13510,10711,2799,2366,5836,938,354,5482,919,1770,1729]])
print('old balanced and new exceptional combined',[(name,len(t),sum(np.isin(t,old)),sum(np.isin(t,exc))) for name,t in [('full',raw),('core',core),('page54',raw[:232]),('page55',raw[232:])]])
# all oriented rectangles with at least 3 rows/cols, every ring, fixed five exceptions. Predeclared target set is all unsolved section lengths plus named prime anchors (no new targets).
shapes=[(a,308//a) for a in range(3,103) if 308%a==0 and 308//a>=3]; masks=[]; tags=[]
for a,b in shapes:
 rr,cc=np.indices((a,b)); d=np.minimum.reduce([rr,a-1-rr,cc,b-1-cc]);
 for k in range(d.max()+1):masks.append((d==k).ravel());tags.append((a,b,k+1))
M=np.array(masks,dtype=np.int16).T; weights=gp.copy();weights[exc]=0; counts=np.ones(29,dtype=int);counts[exc]=0; V=weights[raw]@M; C=counts[raw]@M; q=tags.index((14,22,6)); section_lens=[]
for n in z.namelist():
 if n.endswith('section.json') and 7<=int(n.split('/')[-2][:3])<=15:
  k=json.loads(z.read(n));section_lens.append(sum(c in A for p in k['pages'] for c in p['text']))
targets=np.unique(section_lens+[1033,3301,3299,1031,1229,1259,761,2113]);print('shapes',shapes,'rings',len(tags),'target set',targets)
print('hits',[(tags[i],int(V[i]),int(C[i])) for i in np.flatnonzero(np.isin(V,targets))]); print('raw 1770 ring before filter')
N=50000;rng=np.random.default_rng(1729); tally=np.zeros(7,int); groups=[np.flatnonzero(raw[:232]!=0),232+np.flatnonzero(raw[232:]!=0)];
for _ in range(N//250):
 m=np.tile(raw,(250,1))
 for ids in groups:m[:,ids]=rng.permuted(m[:,ids],axis=1)
 S=weights[m]@M; L=counts[m]@M; H=np.isin(S,targets);tally += [sum(S[:,q]==1729),sum((S[:,q]==1729)&(L[:,q]==27)),sum((S==1729).any(1)),sum(((S==1729)&(L==27)).any(1)),sum(H.any(1)),sum((H&(L==27)).any(1)),sum(((S[:,q]==1729)&(L[:,q]==27)&((m[:,masks[q]]==12).sum(1)==1)))]
print('null counts fixed1729,fixed1729and27,any1729,any1729and27,anyanchor,anyanchorand27,fixed1729and27andEO',tally,'N',N)
