"""Key-stream generators (values 0..28) seeded with a number. Each returns a numpy array of length n."""
import random, hashlib, struct, numpy as np
M32=0xffffffff
def py_randrange(s,n): r=random.Random(s); return np.array([r.randrange(29) for _ in range(n)])
def py_float(s,n): r=random.Random(s); return np.array([int(r.random()*29) for _ in range(n)])
def py_strseed(s,n): r=random.Random(str(s)); return np.array([r.randrange(29) for _ in range(n)])
def np_legacy(s,n): return np.random.RandomState(s & M32).randint(0,29,n)
def np_pcg(s,n): return np.random.default_rng(s).integers(0,29,n)
def glibc(s,n):
    r=[0]*(344+n); s&=M32; r[0]=s if s else 1
    for i in range(1,31):
        x=(16807*r[i-1]) % 2147483647
        r[i]=x
    for i in range(31,34): r[i]=r[i-31]
    for i in range(34,344+n): r[i]=(r[i-31]+r[i-3])&M32
    return np.array([(r[i]>>1)%29 for i in range(344,344+n)])
def msvc(s,n):
    x=s&M32; o=[]
    for _ in range(n): x=(x*214013+2531011)&M32; o.append(((x>>16)&0x7fff)%29)
    return np.array(o)
def java(s,n):
    mask=(1<<48)-1; x=(s^0x5DEECE66D)&mask; o=[]
    while len(o)<n:
        x=(x*0x5DEECE66D+0xB)&mask; u=x>>17; r=u%29
        if u-r+28 < 2**31: o.append(r)
    return np.array(o)
def _hb(name,s,mode,inp,n):
    H=lambda b: hashlib.new(name,b).digest()
    seed=str(s).encode() if inp=='str' else struct.pack('>I',s&M32)
    o=[]; h=seed; i=0
    while len(o)<n:
        if mode=='ctr':
            d=H(seed+str(i).encode()); o.append(int.from_bytes(d,'big')%29); i+=1
        else:
            h=H(h)
            if mode=='bytes': o.extend(b%29 for b in h)
            else: o.append(int.from_bytes(h,'big')%29)
    return np.array(o[:n])
GENS=dict(py_randrange=py_randrange,py_float=py_float,py_strseed=py_strseed,np_legacy=np_legacy,np_pcg=np_pcg,
          glibc=glibc,msvc=msvc,java=java)
for h in ['md5','sha1','sha256','sha512']:
    for mode in ['bytes','int','ctr']:
        for inp in ['str','be4']:
            GENS[f'{h}_{mode}_{inp}']=(lambda h,mode,inp: (lambda s,n: _hb(h,s,mode,inp,n)))(h,mode,inp)
if __name__=="__main__":
    # sanity: glibc srand(1) first rand() = 1804289383 ; msvc srand(1) first = 41 ; java new Random(42).nextInt(29)
    r=[0]*400; print('glibc first raw check', end=' ')
    def glraw(s):
        r=[0]*345; r[0]=s
        for i in range(1,31): r[i]=(16807*r[i-1])%2147483647
        for i in range(31,34): r[i]=r[i-31]
        for i in range(34,345): r[i]=(r[i-31]+r[i-3])&M32
        return r[344]>>1
    print(glraw(1)==1804289383)
    x=(1*214013+2531011)&M32; print('msvc first raw', (x>>16)&0x7fff, '(expect 41)')
    for k,g in GENS.items(): a=g(1389064601,300); assert a.min()>=0 and a.max()<=28 and len(a)==300
    print(len(GENS),'generators ok')
