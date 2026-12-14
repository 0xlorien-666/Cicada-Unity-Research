import numpy as np,sympy as s
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0]);a=np.array([A.index(c) for c in p54+p55 if c in A]);gp=np.array(list(s.primerange(2,110)));ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel();z=a[ids][::-1];lg=np.full(29,-1);lg[[pow(27,i,29) for i in range(28)]]=np.arange(28);e=lg[z]; d=(e[:64]-e[64:])%28;print('difference counts',np.bincount(d,minlength=28));print('match addresses',np.flatnonzero(d==27));print('matched rune pairs',list(zip(z[:64][d==27],z[64:][d==27])));print('matches by row',(d==27).reshape(4,16).sum(1));print('matches by half',(d==27).reshape(4,16).sum(0));rng=np.random.default_rng(128); N=100000
for mode in ['half','row','column']:
 if mode=='half': groups=[np.arange(7,64),np.arange(64,128)]
 elif mode=='row':groups=[np.arange(max(7,i*16),(i+1)*16) for i in range(8)]
 else:groups=[np.arange(i,128,16)[np.arange(i,128,16)>=7] for i in range(16)]
 hits=0;avg=0
 for _ in range(N//500):
  q=np.tile(e,(500,1))
  for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
  k=(((q[:,:64]-q[:,64:])%28)==27).sum(1);hits+=(k>=13).sum();avg+=k.sum()
 print(mode,'tail',hits,N,'mean',avg/N)
# nullspace of GP prefix address vectors, exact 7-bit parity equations
v=gp[z[:7]];print('GP mask nullspace',[m for m in range(128) if all((int(x)&m).bit_count()%2==0 for x in v)]);print('GP addr binary',[format(x,'07b') for x in v])
