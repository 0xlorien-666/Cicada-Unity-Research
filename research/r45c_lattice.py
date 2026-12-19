"""R45c exact integer moment lattice test in Z/2^8."""
import sys,itertools,hashlib,math
from pathlib import Path
import numpy as np
def solve2(A,B,mod):
    A=np.array(A,dtype=np.int64,copy=True)%mod;B=np.array(B,dtype=np.int64,copy=True)%mod
    feasible=np.ones(B.shape[1],bool);bits=0;layers=[]
    while mod>1 and A.shape[0] and A.shape[1]:
        odd=np.argwhere(A%2)
        if not len(odd):
            feasible&=np.all(B%2==0,axis=0);A//=2;B//=2;mod//=2
            continue
        i,j=odd[0];A[[0,i]]=A[[i,0]];B[[0,i]]=B[[i,0]];A[:,[0,j]]=A[:,[j,0]]
        z=pow(int(A[0,0]),-1,mod);A[0]=A[0]*z%mod;B[0]=B[0]*z%mod
        coeff=A[1:,0].copy()
        A=(A[1:,1:]-coeff[:,None]*A[0,1:])%mod
        B=(B[1:]-coeff[:,None]*B[0])%mod
        bits+=mod.bit_length()-1;layers.append(mod)
    if mod>1 and B.shape[0]:feasible&=np.all(B%mod==0,axis=0)
    return feasible,bits,layers
rng=np.random.default_rng(4502)
for mod in [4,8]:
    states=np.array(list(itertools.product(range(mod),repeat=2))).T
    for j in range(15):
        A=rng.integers(mod,size=(2,2));reachable={tuple(x)for x in (A@states%mod).T}
        ok,bits,_=solve2(A,states,mod)
        assert ok.tolist()==[tuple(x)in reachable for x in states.T] and 2**bits==len(reachable)
print('brute-force solver validation 30 systems mod4/8')
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
A=np.array([[int(t)for t in l.split()]for l in raw.decode().strip().replace('\r','').split('\n\n')[1].splitlines()])
n=len(A);S=int(A.sum(1)[0]);assert S==1033
B=[]
for k in range(25):
    x=np.zeros(49,np.int64);x[k]=x[-1-k]=1;B.append(x.reshape(7,7))
B=np.array(B);H=np.array([[*x.sum(1),*x.sum(0),x.trace(),np.fliplr(x).trace()]for x in B]).T
orders=[(1,1),(1,3),(2,2),(3,1),(1,5),(2,4),(3,3),(4,2),(5,1),(2,6),(3,5),(4,4),(5,3),(6,2),(4,6),(6,4)]
z=np.arange(7)-3;M=np.array([np.sum(B*z[:,None]**a*z[None,:]**b,axis=(1,2))for a,b in orders]);assert np.all(M%2==0)
base=np.ones((H.shape[0],1),dtype=np.int64)*S
ok,hbits,hlayers=solve2(H,base,256);assert ok[0]
print('H image log2 size',hbits,'pivot moduli',hlayers)
tag=bytes.fromhex(Path(sys.argv[2]).read_text());assert hashlib.sha256(tag).hexdigest()=='3b9b07d9a26e6d55c432d94d2661fdff3c2b348daed06821f2bdb23184a4b290'
T=np.array(list(tag)).reshape(16,16)
records=np.concatenate([T,T[:,::-1],T.T,T.T[:,::-1]],axis=0)
null=np.random.default_rng(4502).integers(0,256,size=(16,10000))
for mode,J in [('literal moments',M),('orbit-normalized moments',M//2)]:
    N=np.vstack([H,J]);v=A.ravel()[:25]
    def rhs(x):return np.vstack([np.broadcast_to(base,(len(base),x.shape[1])),x])
    ok,bits,layers=solve2(N,rhs((J@v).reshape(16,1)),256);assert ok[0]
    free=bits-hbits;prob=2.**(free-128)
    print(mode,'image log2',bits,'conditional moment log2',free,'possible fraction',prob,'log2 probability',free-128,'pivot moduli',layers)
    ok,_,_=solve2(N,rhs(records.T),256);print('tag feasible rows, reversed rows, cols, reversed cols',[int(sum(x))for x in ok.reshape(4,16)],'out of16 each')
    ok,_,_=solve2(N,rhs(null),256);print('null feasible',int(sum(ok)),'/10000','expected feasible per64 frame',64*prob,'source audio plant exact')
