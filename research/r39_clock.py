"""R39 red-clock calibration and narrow p56->Hollow continuation.
Input same verified R39 bundle; no plaintext emitted."""
import json,hashlib,sys,math
import numpy as np
EXPECTED={"000_a_warning":"8a47614e0afe135437aa36c4bfb1127f0d23f4c9ecde63c07247948c20e83fa8","001_welcome":"bfb44f76bbd9f561277bb9dffd8ad46a3272042c75d6763b7cbef6f7a1879dae","002_some_wisdom":"f7341bb871310e220c4db04337ab1202d9a40e591d5c478f87540a2186265c4c","003_a_koan":"4dd074a0108c06d1037e5cad6cb4bcf83358def3220a3821c8ef0d4522c01969","004_the_loss_of_divinity":"f997ebfcdbbe45d9ff508e0f501d2d82215ae6502276405f8656d11b43ec8cc2","005_a_koan":"71e7aeca4cc026bb8c111e9c8a16befa1d70af195b71fe548544571a990a96bf","006_an_instruction":"0c9387219f3ed2334863d551d7f8c6ed6661bb0719b402df00eaa5c60cef6a95","007_sign_post_cross":"73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73","008_spirals":"24475df7be0a4bc709001a4c2c1c15946193ab8a092082411b2d60bfc38c47dd","009_branches":"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912","010_mobius":"e871f820d29a97a53e93aebcc4fa480c1b719c10eb2390ba02fb5b6303bd1667","011_mayfly":"a3271d054e1b57c578d78dae5cbb31980b08d2bf5ddf7241a3a81622ae4f9c3b","012_wing_tree":"c01bafac61ec72d3a99045d27e3ec219df9681012c1297a5a2090c73f83bbc28","013_cuneiform":"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da","015_hollow":"2a01c34dd91f771f6f397bbe7474bf3b33174cec0258bc3eaf43b5795d068f82","016_an_end":"7a9469c823127490fbdf036a638d085689b51837f2efc6f7491d54a6e1304c3f","017_parable":"dfd2297554e399c2131b003537e1613109495af969d7c427da5bd2ae3dde5455"}

D=json.load(open(sys.argv[1],encoding='utf8'))
for k,h in EXPECTED.items():
    assert hashlib.sha256(json.dumps(D[k]['data'],sort_keys=True).encode()).hexdigest()==h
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
policies=['known','hold-first','hold-red','omit-first','omit-red','reset-red','reset-close-all','reset-page','reset-line']
S={}
for k in EXPECTED:
    if 7<=int(k[:3])<=15:continue
    v=D[k]['data'];x,M=extract(v);t=v['transformers'];y=decode(x,M,t);S[k]=y
    if int(k[:3]) not in [1,5,16]:continue
    r=M[:,0]
    print('clock control',k,'n',len(x),'marked',sum(r),'Fskip',sum(len(a.get('interrupt_indices',[]))for a in t),'first',sum(M[:,1]),'close events',sum(M[:,2]))
    for p in policies:
        a=decode(x,M,t,p)
        print(p,'all',sum(a==y),len(y),'unmarked',sum((a==y)&(~r)),sum(~r))
# LP1 only trained backoff (avoid across-section trigrams)
u=np.zeros(29);b=np.zeros((29,29));g=np.zeros((29,29,29))
for k,y in S.items():
    if int(k[:3])>6:continue
    np.add.at(u,y,1);np.add.at(b,(y[:-1],y[1:]),1);np.add.at(g,(y[:-2],y[1:-1],y[2:]),1)
u=(u+1)/(u.sum()+29)
b=(b+8*u)/(b.sum(1,keepdims=True)+8)
g=(g+8*b[None,:,:])/(g.sum(2,keepdims=True)+8)
log=np.log(g)
def test(x,starts=(0,84),dirs=(1,-1)):
    ans=[]
    for d in dirs:
        v=x[::d];f=np.flatnonzero(v==0)
        masks=np.zeros((1<<len(f),len(v)),bool)
        z=np.arange(len(masks))
        for j,pos in enumerate(f):masks[:,pos]=((z>>j)&1)==1
        idx=np.arange(len(v))[None,:]-np.cumsum(masks,axis=1)
        for st in starts:
            key=(P[(idx+st).clip(0)]-1)%29
            key[masks]=0
            out=(v-key)%29
            sc=log[out[:,:-2],out[:,1:-1],out[:,2:]].mean(1)
            i=sc.argmax();ans.append((float(sc[i]),st,d,int(i),out[i]))
    return ans
x,M=extract(D['016_an_end']['data']);known=S['016_an_end']
a=test(x,(0,),(1,))[0]
print('p56 calibration score/start/direction/mask',a[:4],'exact',sum(a[4]==known),len(x))
print('p56 known reference score',log[known[:-2],known[1:-1],known[2:]].mean(),'best exact?',np.array_equal(a[4],known))
# Known mask is included; score preference is allowed to fail and is reported, not retuned.
f=np.flatnonzero(x==0); scores=[]
for m in range(1<<len(f)):
    sk=np.zeros(len(x),bool);sk[f]=[(m>>j)&1 for j in range(len(f))]
    ix=np.arange(len(x))-np.cumsum(sk);kk=(P[ix.clip(0)]-1)%29;kk[sk]=0;out=(x-kk)%29
    scores.append((log[out[:-2],out[1:-1],out[2:]].mean(),m,np.sum(out==known)))
print('p56 top masks score,mask,agreement',sorted(scores,reverse=True)[:5])
assert max(row[2] for row in scores)==len(x)

# planted real solved LP1 sample with two actual F interrupts, exact continuation offset
y=S['005_a_koan'][:308]
skip=np.zeros(len(y),bool);skip[np.flatnonzero(y==0)[:2]]=True
idx=np.arange(len(y))-np.cumsum(skip)
key=(P[(idx+84).clip(0)]-1)%29;key[skip]=0
sim=(y+key)%29
print('plant f',sum(sim==0),'skips',sum(skip))
p=max(test(sim),key=lambda p:p[0]);print('plant best',p[:4],'exact',sum(p[4]==y),len(y))
assert np.array_equal(y,(sim-key)%29)
h,M=extract(D['015_hollow']['data'])
print('Hollow n',len(h),'F',sum(h==0),'raw score',log[h[:-2],h[1:-1],h[2:]].mean())
obs=test(h)
for score,st,d,m,o in obs:print('Hollow family',st,d,'models',2**sum(h==0),'best score',score,'mask',m)
null=np.array([[a[0]for a in test(np.roll(h,i))]for i in range(1,len(h))])
raw=np.array([a[0]for a in obs])
print('rotation upper per family',np.sum(null>=raw,axis=0),'of',len(null))
print('all-family max observed',raw.max(),'null max median',np.median(null.max(1)),'upper',sum(null.max(1)>=raw.max()),'of',len(null))

