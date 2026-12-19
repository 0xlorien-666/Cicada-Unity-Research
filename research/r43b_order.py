"""R43b: oracle order identification and fixed literal rank framing."""
import json,sys,re,hashlib,math,itertools
from pathlib import Path
from collections import Counter
import numpy as np
data=json.loads(Path(sys.argv[1]).read_text())
raw=bytes.fromhex(Path(sys.argv[2]).read_text());assert hashlib.sha256(raw).hexdigest()=='3b9b07d9a26e6d55c432d94d2661fdff3c2b348daed06821f2bdb23184a4b290'
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],dtype=np.int64)
def seq(s):return np.array([A.index(c)for c in s if c in A],dtype=np.int64)
def text(k):return ''.join(p['text']for p in data[k]['data']['pages'])
def groups(k):
    return [q for s in re.split('[-.]',text(k)) if len(q:=seq(s))]
def prime_stream(n):
    p=[];i=2
    while len(p)<n:
        if all(i%q for q in p if q*q<=i):p.append(i)
        i+=1
    return np.array(p)
def decoded(k):
    g=groups(k);a=np.concatenate(g);b=a.copy()
    for t in data[k]['data']['transformers']:
        ty=t['type']
        if ty=='ShiftTransformer':b=(b+t['shift'])%29;continue
        if ty=='AtbashTransformer':b=28-b;continue
        if ty=='UnsolvedTransformer':return g
        if ty=='VigenereTransformer':stream=seq(t['key']);sgn=-1
        elif ty=='TotientPrimeTransformer':stream=prime_stream(len(b))-1;sgn=1 if t['add'] else -1
        else:raise ValueError(ty)
        skip=set(t.get('interrupt_indices',[]));j=0
        for i in range(len(b)):
            if i not in skip:
                b[i]=(b[i]+sgn*stream[j%len(stream)])%29
                j+=1
    return np.split(b,np.cumsum([len(q)for q in g])[:-1])
def multspace(x):
    n=math.factorial(len(x))
    for v in Counter(map(int,x)).values():n//=math.factorial(v)
    return n
def unrank(inventory,n):
    c=Counter(map(int,inventory));out=[];assert 0<=n<multspace(inventory)
    for _ in inventory:
        for k in sorted(c):
            if c[k]==0:continue
            c[k]-=1
            count=math.factorial(sum(c.values()))
            for v in c.values(): count//=math.factorial(v)
            if n<count:
                out.append(k);break
            n-=count;c[k]+=1
    return out
def rank(x):
    c=Counter(map(int,x));r=0
    for item in x:
        for k in sorted(c):
            if k>=item:break
            if c[k]==0:continue
            c[k]-=1
            count=math.factorial(sum(c.values()))
            for v in c.values():count//=math.factorial(v)
            r+=count;c[k]+=1
        c[int(item)]-=1
    return r
def ordercheck(x):
    a=np.array(sorted(set(itertools.permutations(map(int,x)))),dtype=np.int64)
    w=np.arange(1,8)
    v=np.stack([a@w,P[a]@w,a@(w*w)],axis=1)
    t=np.array([x@w,P[x]@w,x@(w*w)])
    return len(a),int(sum(v[:,0]==t[0])),int(sum(np.all(v[:,:2]==t[:2],axis=1))),int(sum(np.all(v==t,axis=1))),int(sum(np.all(v%29==t%29,axis=1)))
def report(label,G):
    z=[ordercheck(q)for q in G if len(q)==7]
    if not z:return
    a=np.array(z)
    print('order',label,'n',len(a),'unique W/WG/WGV/mod',np.sum(a[:,1:]==1,axis=0).tolist(),'medians',np.median(a,axis=0).tolist(),'max',np.max(a,axis=0).tolist())
for k in data:
    report(k+' raw',groups(k))
    if k!='007_sign_post_cross':report(k+' decoded',decoded(k))
G=groups('007_sign_post_cross');x=np.concatenate(G)
print('target order buckets',ordercheck(x[376:383]))
M=[multspace(q)for q in G];W=[(m-1).bit_length()for m in M];total=math.prod(M);factorial_all=math.prod(math.factorial(len(q))for q in G)
assert len(G)==158 and len(x)==729
print('opening group count',len(G),'permutation integer capacity',(total-1).bit_length(),'separate fixed widths',sum(W),'no repeats capacity',(factorial_all-1).bit_length(),'no repeats width sum',sum((math.factorial(len(q))-1).bit_length()for q in G),'tag bits',8*len(raw))
print('permutation log2',math.log2(total),'tag overhead bits',8*len(raw)-(total-1).bit_length());print('group rank max width',max(W))
for mode,r in [('forward bytes',raw),('reversed bytes',raw[::-1])]:
    val=int.from_bytes(r,'big');print('mixed rank',mode,'tag integer bit length',val.bit_length(),'in range',val<total)
    bits=''.join(f'{x:08b}'for x in r)
    for rev in [False,True]:
        rr=M[::-1]if rev else M;ww=W[::-1]if rev else W
        i=0;overflow=0
        for m,w in zip(rr,ww):
            n=int(bits[i:i+w],2)if w else 0;i+=w;overflow+=int(n>=m)
        print('fixed widths',mode,'group reverse',rev,'overflow',overflow,'consumed',i,'leftover',len(bits)-i)
ranks=[rank(q)for q in G];plant=sum(0 for q in G);mixed=0
for q,m in zip(ranks,M):mixed=mixed*m+q
r=mixed;out=[]
for m in M[::-1]:r,j=divmod(r,m);out.append(j)
assert r==0 and out[::-1]==ranks
print('plant all groups exact',sum(unrank(q,j)==q.tolist()for q,j in zip(G,ranks)),'of',len(G),'plant mixed bit length',mixed.bit_length())
