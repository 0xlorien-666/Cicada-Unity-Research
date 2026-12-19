"""R39. Input bundle keyed by section directory, each value {'blob': ..., 'data': parsed section.json}.
See R39 report for exact pinned source and hashes. Only aggregate statistics printed."""
import sys,json,hashlib,math
import numpy as np
EXPECTED={"000_a_warning":"8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8","001_welcome":"bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae","002_some_wisdom":"f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c","003_a_koan":"4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969","004_the_loss_of_divinity":"f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2","005_a_koan":"71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf","006_an_instruction":"0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95","007_sign_post_cross":"73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73","008_spirals":"24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd","009_branches":"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912","010_mobius":"e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667","011_mayfly":"a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b","012_wing_tree":"c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28","013_cuneiform":"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da","014_spiral_branches":"fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34","015_hollow":"2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82","016_an_end":"7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f","017_parable":"dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455"}


import re
D=json.load(open(sys.argv[1],encoding='utf8'))
for k,h in EXPECTED.items():assert hashlib.sha256(json.dumps(D[k]['data'],sort_keys=True).encode()).hexdigest()==h
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def extract(v):
    seq=[];meta=[]
    for p in v['pages']:
        red=False;first=False;line=True;page=True;leave=False;had_rune=False;leave_rune=False
        for c in p['text']:
            if c=='<':red=True;first=True;had_rune=False
            elif c=='>':leave=red;leave_rune=red and had_rune;red=False;first=False
            elif c=='\n':line=True
            if c not in A:continue
            seq.append(A.index(c));meta.append([red,first,leave,page,line,leave_rune]);had_rune|=red
            first=False;leave=False;leave_rune=False;line=False;page=False
    return np.array(seq),np.array(meta,dtype=bool)
def primes(n):
    ans=[];k=2
    while len(ans)<n:
        if all(k%p for p in ans if p*p<=k):ans.append(k)
        k+=1
    return np.array(ans)
P=primes(2000)
def decode(x,M,transformers,policy='known'):
    y=x.copy()
    for t in transformers:
        typ=t['type']
        if typ=='ShiftTransformer':y=(y+t['shift'])%29;continue
        if typ=='AtbashTransformer':y=28-y;continue
        skips=set(t.get('interrupt_indices',[]))
        if typ=='VigenereTransformer':
            stream=np.array([A.index(c)for c in t['key']]);sign=-1
        elif typ=='TotientPrimeTransformer':
            stream=P-1;sign=1 if t['add'] else -1
        else:raise ValueError(typ)
        j=0
        for i,(red,first,leave,page,line,leave_rune) in enumerate(M):
            if (policy=='reset-close-all' and leave) or (policy=='reset-red' and leave_rune) or (policy=='reset-page' and page) or (policy=='reset-line' and line):j=0
            if i in skips:continue
            hold=(policy in ['hold-first','omit-first'] and first) or (policy in ['hold-red','omit-red'] and red)
            omit=(policy=='omit-first' and first)or(policy=='omit-red' and red)
            if not omit:y[i]=(y[i]+sign*stream[j%len(stream)])%29
            if not hold:j+=1
    return y

def seq(t):return np.array([A.index(c)for c in t if c in A],int)
def groups(pages):
    t=''.join(p['text']for p in pages).replace('\n','')
    return [q for q in (seq(t)for t in re.split(r'[-.]',t))if len(q)]
opening=D['007_sign_post_cross']['data']['pages'];G=groups(opening)
tagpages=[p for p in D['014_spiral_branches']['data']['pages']if p['number'] in (49,50,51)]
T=np.concatenate([seq(p['text'])for p in tagpages])
assert len(G)==len(T)==158 and sum(map(len,G))==729
gp=primes(29)
sizes=np.array(list(map(len,G)))
X=np.array([sizes%29,[g[0]for g in G],[g[-1]for g in G],[g.sum()%29 for g in G],[gp[g].sum()%29 for g in G],[(g[-1]-g[0])%29 for g in G],[(g*np.arange(1,len(g)+1)).sum()%29 for g in G]])
names=['length','first','last','index sum','GP sum','last-first','weighted index']
def check(t):
    v=[]
    for d in [1,-1]:
        for name,x in zip(names,X):
            z=np.bincount((t[::d]-x)%29,minlength=29)
            v.append((int(z.max()),name,d,int(z.argmax()),int(z[0])))
    return v
obs=check(T)
for row in obs:print('checksum',row)
null=np.array([max(v[0]for v in check(np.roll(T,j)))for j in range(1,len(T))])
best=max(obs)
print('best checksum',best,'rotations >=',sum(null>=best[0]),len(null),'median/95/max',np.quantile(null,[.5,.95,1]))
print('plant checksum',max(check(X[3])))
print('central tag addresses 1-based 79,80 raw idx',T[78:80].tolist(),'GP',gp[T[78:80]].tolist(),'opening group sizes',sizes[78:80].tolist())
print('p49/p51 split after group66 rune offset',int(sizes[:66].sum()),'opening page ends',np.cumsum([len(seq(p['text']))for p in opening]).tolist())
print('groups75-82 lengths',sizes[74:82].tolist())
for k in EXPECTED:
    if 7<=int(k[:3])<=15:print('section word count',k,len(groups(D[k]['data']['pages'])))
# P50 unique zero-rune physical page.
pg=[p for k in EXPECTED if 7<=int(k[:3])<=15 for p in D[k]['data']['pages']]
print('numeric-only/empty pages and neighboring rune counts',[(p['number'],len(seq(pg[j-1]['text'])),len(seq(pg[j+1]['text'])))for j,p in enumerate(pg)if 0<j<len(pg)-1 and len(seq(p['text']))==0])
# Use prior frozen R39 known clock and trigram counts (LP1 only).
S={}
for k in EXPECTED:
    if 7<=int(k[:3])<=15:continue
    v=D[k]['data'];x,M=extract(v);S[k]=decode(x,M,v['transformers'])
u=np.zeros(29);b=np.zeros((29,29));g=np.zeros((29,29,29))
for k,y in S.items():
    if int(k[:3])>6:continue
    np.add.at(u,y,1);np.add.at(b,(y[:-1],y[1:]),1);np.add.at(g,(y[:-2],y[1:-1],y[2:]),1)
u=(u+1)/(u.sum()+29);b=(b+8*u)/(b.sum(1,keepdims=True)+8);g=(g+8*b[None,:,:])/(g.sum(2,keepdims=True)+8)
L=np.log(g)
def score(x):return float(L[x[:-2],x[1:-1],x[2:]].mean())
def shift(x,t):
    res=[]
    for d in [1,-1]:
        for a in [1,-1]:
            y=(x+a*np.repeat(t[::d],sizes))%29
            res.append((score(y),d,a,y))
    return res
x=np.concatenate(G)
print('raw score',score(x),'known p56/p57',[score(S[k])for k in ['016_an_end','017_parable']])
res=shift(x,T)
for row in res:print('word shift',row[:3])
best=max(res,key=lambda v:v[0])
null=np.array([max(v[0]for v in shift(x,np.roll(T,j)))for j in range(1,len(T))])
print('shift best score',best[:3],'rotation upper',sum(null>=best[0]),len(null),'median/95/max',np.quantile(null,[.5,.95,1]))
p=S['003_a_koan'][:729]
assert len(p)==len(x)
c=(p+np.repeat(T,sizes))%29
plant=shift(c,T)
print('word shift plant exact',[(a,b,int(sum(y==p)))for _,a,b,y in plant],'best',max(plant,key=lambda v:v[0])[:3],'true score',score(p))

