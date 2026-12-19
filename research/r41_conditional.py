"""R39. Input bundle keyed by section directory, each value {'blob': ..., 'data': parsed section.json}.
See R39 report for exact pinned source and hashes. Only aggregate statistics printed."""
import sys,json,hashlib,math
import numpy as np
EXPECTED={"000_a_warning":"8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8","001_welcome":"bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae","002_some_wisdom":"f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c","003_a_koan":"4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969","004_the_loss_of_divinity":"f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2","005_a_koan":"71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf","006_an_instruction":"0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95","007_sign_post_cross":"73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73","008_spirals":"24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd","009_branches":"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912","010_mobius":"e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667","011_mayfly":"a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b","012_wing_tree":"c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28","013_cuneiform":"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da","014_spiral_branches":"fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34","015_hollow":"2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82","016_an_end":"7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f","017_parable":"dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455"}

D=json.load(open(sys.argv[1],encoding='utf-8'))
for k,h in EXPECTED.items():
    assert hashlib.sha256(json.dumps(D[k]['data'],sort_keys=True).encode()).hexdigest()==h
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
names=['F parity','F elapsed','angle membership','separator','line','angle close elapsed']
levels=[2,3,2,2,2,3]
def state_distance(d,low):
    if d<=low:return 0
    if d<=28:return 1
    return 2
def extract(v):
    pages=[]; n=0;nf=0;lastF=-10000;lastClose=-10000;red=False
    for p in v['pages']:
        rows=[]; prev=None; delim=''; runes=[]; redn=0
        for ch in p['text']:
            if ch=='<':red=True
            if ch=='>':red=False;lastClose=n
            if ch not in A:
                delim+=ch;continue
            x=A.index(ch)
            cur=(x,n,nf%2,state_distance(n-lastF,7),int(red),state_distance(n-lastClose,7))
            runes.append(x);redn+=int(red)
            if prev is not None:
                a,_,par,elapsed,r,close=prev
                rows.append((a,x,par,elapsed,int(r or red),int('-' in delim or '.' in delim),int('\n' in delim),close))
            if x==0:nf+=1;lastF=n
            n+=1;prev=cur;delim=''
        pages.append((p.get('number',p.get('filename','unknown')),np.array(rows,dtype=int).reshape(-1,8),np.array(runes,dtype=int),redn))
    return pages
keys=[k for k in EXPECTED if 7<=int(k[:3])<=15]
groups=[];S=[];F=[];Y=[]
for i,k in enumerate(keys):
    pg=extract(D[k]['data'])
    repeats=sum(np.sum(r[:,0]==r[:,1]) for _,r,_,_ in pg)
    used=0
    for p,r,x,redn in pg:
        good=(r[:,0]!=r[:,1])&(r[:,0]!=0)&(r[:,1]!=0)
        r=r[good];f=r[:,2:];y=(r[:,1]-r[:,0])%29-1
        groups.append((len(Y),len(Y)+len(y)))
        S.extend([i]*len(y));F.extend(f);Y.extend(y);used+=len(y)
    print(k,'pages',len(pg),'runes',sum(len(x)for _,_,x,_ in pg),'repeat',repeats,'eligible',used)
S=np.array(S);F=np.array(F);Y=np.array(Y);ns=len(keys)
print('Total',len(Y),'categories',[[int(sum(F[:,j]==i))for i in range(levels[j])]for j in range(6)])
def scores(F,Y):
    base=np.bincount(28*S+Y,minlength=ns*28).reshape(ns,28)
    base_train=base.sum(0)-base
    prior=(base_train+.5)/(base_train.sum(1,keepdims=True)+14)
    baseline=(base*np.log(prior)).sum(1)
    out=[]
    for j,k in enumerate(levels):
        test=np.bincount((S*k+F[:,j])*28+Y,minlength=ns*k*28).reshape(ns,k,28)
        tr=test.sum(0)-test
        probs=(tr+112*prior[:,None,:])/(tr.sum(2,keepdims=True)+112)
        out.append((test*np.log(probs)).sum((1,2))-baseline)
    return np.array(out)
obs=scores(F,Y)
print('section order',keys)
for j,n in enumerate(names):
    print(n,'gain/rune',round(obs[j].sum()/len(Y),7),'wins',int(sum(obs[j]>0)),'section gains',np.round(obs[j]/np.bincount(S),6))
rng=np.random.default_rng(3301);B=500
null=[]
for b in range(B):
    perm=F.copy()
    for l,r in groups:perm[l:r]=F[rng.permutation(np.arange(l,r))]
    null.append(scores(perm,Y).sum(1)/len(Y))
null=np.array(null);o=obs.sum(1)/len(Y)
for j,n in enumerate(names):print(n,'empirical upper',int(sum(null[:,j]>=o[j])),B,'max-null upper',int(sum(null.max(1)>=o[j])),B)
print('max-null 95%',np.quantile(null.max(1),.95),'observed max',o.max())
# Positive control: inject state-specific bins into real feature layout. This is a pair-table plant, not a real rune stream.
py=Y.copy();m=rng.random(len(Y))<.25;py[m]=F[m,0]
po=scores(F,py);pn=[]
for b in range(B):
    perm=F.copy()
    for l,r in groups:perm[l:r]=F[rng.permutation(np.arange(l,r))]
    pn.append(scores(perm,py).sum(1)/len(Y))
pn=np.array(pn);print('plant parity gain',po[0].sum()/len(Y),'wins',sum(po[0]>0),'max-null upper',sum(pn.max(1)>=po[0].sum()/len(Y)),B)
# Known solved control, aggregate only. Decrypt pinned known transforms with interrupts omitted from key clock.
def prime_list(n):
    from itertools import count
    ans=[]
    for k in count(2):
        if all(k%p for p in ans if p*p<=k):ans.append(k)
        if len(ans)==n:return np.array(ans)
def counts(x,lengths):
    start=0;nt=0;rep=0
    for l in lengths:
        z=x[start:start+l];nt+=max(0,l-1);rep+=np.sum(z[1:]==z[:-1]);start+=l
    return int(rep),nt
for k in EXPECTED:
    if k in keys:continue
    v=D[k]['data'];pg=extract(v);lengths=[len(x)for _,_,x,_ in pg];x=np.concatenate([x for _,_,x,_ in pg]);y=x.copy();interrupts=[]
    for t in v['transformers']:
        typ=t['type'];mask=np.ones(len(y),bool);skip=t.get('interrupt_indices',[]);mask[skip]=False;interrupts.extend(skip)
        if typ=='AtbashTransformer':y=28-y
        elif typ=='ShiftTransformer':y=(y+t['shift'])%29
        elif typ=='VigenereTransformer':
            key=np.array([A.index(c)for c in t['key']])
            y[mask]=(y[mask]-key[np.arange(sum(mask))%len(key)])%29
        elif typ=='TotientPrimeTransformer':
            q=prime_list(int(sum(mask)))-1;y[mask]=(y[mask]+(q if t['add'] else -q))%29
        else:raise ValueError(typ)
    print('known control',k,'raw',counts(x,lengths),'decoded',counts(y,lengths),'interrupts',len(interrupts),'F raw/decoded',sum(x==0),sum(y==0),'marked runes',sum(r for _,_,_,r in pg))


