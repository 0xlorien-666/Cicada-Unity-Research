"""R42: preregistered aggregate tests; input sections.json, canon.hex.
Physical split corrected from pinned Campaign VII: 80/104/72.
"""
import sys,json,hashlib,re
import numpy as np
from pathlib import Path
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
D=json.loads((root/'sections.json').read_text())
for d,h in zip(D,['73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73','fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34']):
    digest=hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()
    print('section canonical sha256',digest);assert digest==h
raw=bytes.fromhex((root/'canon.hex').read_text()); assert len(raw)==256
print('tag sha256',hashlib.sha256(raw).hexdigest())
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
GP=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
def seq(s):return np.array([A.index(c)for c in s if c in A],int)
def groups(pages):return [g for s in re.split('[-.]',''.join(p['text']for p in pages).replace('\n','')) if len(g:=seq(s))]
G=groups(D[0]['pages']); G0=groups(D[0]['pages'][:1]); T=np.concatenate([seq(p['text'])for p in D[1]['pages']if p['number']in (49,50,51)])
B=np.array(list(raw));M=B[80:184]; assert len(G)==len(T)==158 and sum(map(len,G))==729 and sum(map(len,G0))==262
print('physical table split',80,len(M),72,'p0 groups',len(G0))
for off in [0,1]:
    valid=B[(B>=off)&(B<158+off)]-off
    print('group addresses base',off,'eligible',len(valid),'unique',len(set(valid)),'missing',158-len(set(valid)))
    valid=M[(M>=off)&(M<262+off)]-off
    print('p0 addresses base',off,'eligible',len(valid),'unique',len(set(valid)),'complement',262-len(set(valid)))
def d4(a):
    for flip in [False,True]:
        for k in range(4):
            yield np.rot90(np.fliplr(a)if flip else a,k)
base=np.arange(256).reshape(16,16)
maps={}; removed={}
for orientation,a in enumerate(d4(base)):
    for corner_pair in [0,1]:
        mask=np.ones((16,16),bool)
        if corner_pair==0: corners=[(slice(0,7),slice(0,7)),(slice(9,16),slice(9,16))]
        else: corners=[(slice(0,7),slice(9,16)),(slice(9,16),slice(0,7))]
        for c in corners:
            mask[c]=False
            for j,z in enumerate(d4(a[c])):
                removed.setdefault(tuple(z.ravel()),(orientation,corner_pair,j))
        maps.setdefault(tuple(a[mask]),(orientation,corner_pair))
for a in [np.arange(256),np.arange(255,-1,-1)]: maps.setdefault(tuple(a[49:-49]),('linear',int(a[0])))
I=np.array(list(maps)); R=np.array(list(removed)); assert I.shape[1]==158 and R.shape[1]==49
sizes=np.array(list(map(len,G)))
X=np.array([T,sizes%29,[g[0]for g in G],[g[-1]for g in G],[g.sum()%29 for g in G],[GP[g].sum()%29 for g in G],[(g[-1]-g[0])%29 for g in G],[(g*np.arange(1,len(g)+1)).sum()%29 for g in G]])
names=['tag rune','length','first','last','index sum','GP sum','last-first','weighted index']
audio=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]]).ravel()%29
def hist(z):
    z=z.reshape(-1,z.shape[-1]);return np.bincount((z+29*np.arange(len(z))[:,None]).ravel(),minlength=29*len(z)).reshape(-1,29)
def retained(b):
    h=hist((b[I][:,None,:]-X[None,:,:])%29).reshape(len(I),len(X),29)
    index=np.unravel_index(np.argmax(h),h.shape)
    return int(h[index]),index
def aud(b):
    h=hist((b[R]-audio)%29)
    index=np.unravel_index(np.argmax(h),h.shape)
    return int(h[index]),index
print('unique masks',len(I),'unique audio maps',len(R),'retained candidate shifts',len(I)*len(X)*29,'audio candidate shifts',len(R)*29)
obs,idx=retained(B); print('retained best',obs,'map',list(maps.values())[idx[0]],'summary',names[idx[1]],'offset',idx[2])
ao,ai=aud(B);print('audio best',ao,'map',list(removed.values())[ai[0]],'offset',ai[1])
for name,f,v in [('retained',retained,obs),('audio',aud,ao)]:
    null=np.array([f(np.roll(B,j))[0]for j in range(1,256)])
    print(name,'null >=',sum(null>=v),'/',len(null),'median/95/max',np.quantile(null,[.5,.95,1]).tolist())
p=B.copy();p[I[0]]=X[0];print('retained plant',retained(p)[0])
p=B.copy();p[R[0]]=audio;print('audio plant',aud(p)[0])
Q,Mrem=divmod(M,60);lens=(np.array(list(map(len,G0)))-1)%5
print('base60 q counts',np.bincount(Q,minlength=5).tolist())
def qstats(ls):
    vals=[]
    for off in [0,1]:
        valid=(Mrem>=off)&(Mrem<len(ls)+off)
        address=Mrem[valid]-off
        k=int(sum(Q[valid]==ls[address])); n=int(sum(valid))
        vals.append((k/n,k,n,len(set(address))))
    return vals
q=qstats(lens);print('base60 address match (acc,k,n,unique), bases0/1',q)
rng=np.random.default_rng(4242);mx=max(x[0]for x in q)
null=np.array([max(x[0]for x in qstats(rng.permutation(lens)))for _ in range(10000)])
print('base60 null >=',sum(null>=mx),'/',len(null),'median/95/max',np.quantile(null,[.5,.95,1]).tolist())
