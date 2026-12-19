"""R39. Input bundle keyed by section directory, each value {'blob': ..., 'data': parsed section.json}.
See R39 report for exact pinned source and hashes. Only aggregate statistics printed."""
import sys,json,hashlib,math
import numpy as np
EXPECTED={"000_a_warning":"8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8","001_welcome":"bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae","002_some_wisdom":"f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c","003_a_koan":"4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969","004_the_loss_of_divinity":"f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2","005_a_koan":"71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf","006_an_instruction":"0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95","007_sign_post_cross":"73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73","008_spirals":"24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd","009_branches":"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912","010_mobius":"e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667","011_mayfly":"a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b","012_wing_tree":"c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28","013_cuneiform":"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da","014_spiral_branches":"fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34","015_hollow":"2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82","016_an_end":"7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f","017_parable":"dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455"}


import re
D=json.load(open(sys.argv[1],encoding='utf8'))
for k,h in EXPECTED.items():assert hashlib.sha256(json.dumps(D[k]['data'],sort_keys=True).encode()).hexdigest()==h
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def seq(t):return np.array([A.index(c)for c in t if c in A],int)
from itertools import count
def primes(n):
    a=[]
    for j in count(2):
        if all(j%p for p in a if p*p<=j):a.append(j)
        if len(a)==n:return np.array(a)
gp=primes(29)
samples=[]
# pinned known oversized cap locations (section, page index within section, page-local 1-based)
targets=[('001_welcome',0,1),('001_welcome',1,144),('005_a_koan',0,1),('016_an_end',0,1)]
for sec,page,loc in targets:
    v=D[sec]['data']
    lens=[len(seq(p['text']))for p in v['pages']]
    x=np.concatenate([seq(pg['text'])for pg in v['pages']])
    tr=v['transformers'][0]
    sk=np.zeros(len(x),bool);sk[tr.get('interrupt_indices',[])]=True
    assert np.all(x[sk]==0)
    k=np.zeros(len(x),int);idx=np.arange(int(sum(~sk)))
    if tr['type']=='VigenereTransformer':
        key=seq(tr['key']);k[~sk]=key[idx%len(key)]
    elif tr['type']=='TotientPrimeTransformer':
        assert tr['add']==False;k[~sk]=primes(len(idx))-1
    else:raise ValueError(tr)
    k%=29
    t=v['pages'][page]['text'];groups=[]
    for m in re.finditer(r'<[^>]*>',t):
        q=seq(m.group())
        if len(q):groups.append((len(seq(t[:m.start()])),q))
    j=next(j for j,(p,q)in enumerate(groups)if p==loc-1)
    p,h=groups[j];left=p+len(h)
    right=min(left+29,groups[j+1][0] if j+1<len(groups)else lens[page])
    assert right>left
    off=sum(lens[:page])
    ks=k[off+left:off+right];skip=sk[off+left:off+right]
    print(sec,'page',page,'cap local1',loc,'cap index',h[0],'marked runes',len(h),'body count',len(ks),'skips',sum(skip),'start clock',left+off-int(sum(sk[:left+off])),'known offset checksum',int(ks.sum()))
    samples.append((h,skip,ks))
labels=[('direct',v,'none')for v in ['idx','GP']]+[(op,v,seed)for op in ['add','sub','mul']for v in ['idx','GP']for seed in ['zero','idx','GP']]
def make(h,skip):
    n=int(sum(~skip));m=[]
    for op,v,seed in labels:
        z=h[1:] if v=='idx' else gp[h[1:]]%29
        z=np.resize(z,n);cap={'zero':0,'idx':h[0],'GP':gp[h[0]]%29,'none':0}[seed]
        if op=='direct':w=z
        elif op=='add':w=(cap+np.cumsum(z))%29
        elif op=='sub':w=(cap-np.cumsum(z))%29
        else:
            w=np.empty(n,int);s=cap
            for j,a in enumerate(z):s=s*int(a)%29;w[j]=s
        o=np.zeros(len(skip),int);o[~skip]=w;m.append(o)
    return np.array(m)
X=[make(h,skip)for h,skip,k in samples]
total=sum(int(sum(~s))for h,s,k in samples)
pc=np.array([np.sum((m==k)&(~s),axis=1)for m,(h,s,k)in zip(X,samples)]).T
print('models',len(labels),'distinct pooled vectors',len(np.unique(np.concatenate(X,axis=1),axis=0)),'noninterrupt counts',[int(sum(~s))for h,s,k in samples],'total',total)
for label,row in zip(labels,pc):print(label,'matches',row.tolist(),'pooled',int(sum(row)))
best=pc.sum(1).max();print('best pooled',int(best),total,'best labels',[l for l,z in zip(labels,pc.sum(1))if z==best],'exact vectors per sample',np.sum(pc==np.array([sum(~s)for h,s,k in samples]),axis=0).tolist())
# frozen header shuffle null
rng=np.random.default_rng(3301);B=5000;null=[]
for b in range(B):
    counts=np.zeros(len(labels),int)
    for h,skip,k in samples:
        q=h.copy();q[1:]=rng.permutation(q[1:])
        counts+=np.sum((make(q,skip)==k)&(~skip),axis=1)
    null.append(counts.max())
null=np.array(null);print('header-shuffle max median/95/max',np.quantile(null,[.5,.95,1]),'upper',sum(null>=best),B)
# plant same model all samples, generate offsets from explicit formula
pi=labels.index(('add','idx','idx'));plant=[m[pi]for m in X]
ct=np.array([np.sum((m==k)&(~s),axis=1)for m,k,(h,s,_)in zip(X,plant,samples)]).sum(0)
print('plant perfect pooled models',[l for l,z in zip(labels,ct)if z==total], 'best',ct.max(),total)
assert ct[pi]==total

