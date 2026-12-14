import numpy as np,pandas as pd,zipfile,json
from sympy import primerange,Matrix
from pathlib import Path
from collections import Counter
R=Path(__file__).parent; Z=R/'cicada_work/cicada5-research.zip';p=29
C=np.array([[4,9,4],[22,16,18],[1,27,11]])
D=26*C%p; N=29**3-1; v=np.array([1,0,0]); X=[]
for _ in range(N): X.append(v.copy());v=D@v%p
X=np.array(X);a=X[:,0]; assert len(set(map(tuple,X)))==N and np.array_equal(v,[1,0,0]); assert np.all((np.roll(a,-3)+6*np.roll(a,-2)-11*np.roll(a,-1)+3*a)%p==0)
print('D',D.tolist(),'polynomial',Matrix(D).charpoly().as_expr(),'reduced coefficients',[1,6,18,3]); print('orbit',len(X),'first 16',a[:16].tolist())
# Exact periodic correlations for additive characters, and F-mask correlations.
s=np.exp(2j*np.pi*a/p); corr=np.fft.ifft(abs(np.fft.fft(s))**2); print('character correlation zero lag',corr[0].real,'off lag min/max',corr[1:].real.min(),corr[1:].real.max(),'max imaginary',abs(corr.imag).max())
f=(a==0).astype(int); fc=np.rint(np.fft.ifft(abs(np.fft.fft(f))**2).real).astype(int);print('F-mask correlation distribution offzero',dict(Counter(fc[1:])))
print('zero runs exactly 1,2,3',int(sum((a==0)&(np.roll(a,1)!=0)&(np.roll(a,-1)!=0))),int(sum((a==0)&(np.roll(a,1)!=0)&(np.roll(a,-1)==0))),int(sum((a==0)&(np.roll(a,-1)==0)&(np.roll(a,-2)==0))))
with zipfile.ZipFile(Z) as z:
 d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos']);good=set(map(tuple,json.loads(z.read('cicada5/geom/good_lines.json')))); frames=np.loadtxt(z.open('cicada5/audio/frames.txt'),dtype=int)
lines=[(int(pg),int(li),g.rune.to_numpy()) for (pg,li),g in d.groupby(['page','line']) if (pg,li) in good and pg<56]; print('mapped accepted unsolved lines',len(lines),'runes',sum(len(x) for _,_,x in lines))
GP=np.array(list(primerange(2,110))); K=(np.array(list(primerange(2,1000)))[:84]-1)%29
# Fixed recurrence on rune indices, plus two representations and both orientations. No crossing incomplete lines.
coef=np.array([-3,11,-6]); triples=lambda x:np.lib.stride_tricks.sliding_window_view(x,4)
def matches(x):
 w=triples(x);return int(sum((w[:,:3]@coef-w[:,3])%p==0)),len(w)
print('known prime clock recurrence forward/reverse',matches(K),matches(K[::-1]));print('positive control',matches(a[:84]))
sets={'all mapped':lines,'wing-tree':[(pg,li,x) for pg,li,x in lines if 27<=pg<=32],'rest':[(pg,li,x) for pg,li,x in lines if not 27<=pg<=32]}
for name,ll in sets.items():
 for rep in ('index','GP residue','totient residue'):
  for reverse in (False,True):
   vv=[(x if rep=='index' else (GP[x]-(rep=='totient residue'))%p)[::-1] if reverse else (x if rep=='index' else (GP[x]-(rep=='totient residue'))%p) for _,_,x in ll if len(x)>=4]; m,n=np.sum([matches(x) for x in vv],axis=0);print(name,rep,'reverse',reverse,int(m),int(n),round(m/n,5))
# Test fixed recurrence residuals with fixed page/line inventories, F locations; compare max of six representation/direction tests.
rng=np.random.default_rng(761); B=2000
for name in ('all mapped','wing-tree'):
 ll=sets[name]; obs=np.zeros(6,int); sim=np.zeros((B,6),int); nn=0
 for _,_,x in ll:
  if len(x)<4:continue
  nn+=len(x)-3; mat=np.tile(x,(B+1,1));ii=np.flatnonzero(x!=0);mat[1:,ii]=rng.permuted(mat[1:,ii],axis=1)
  for j,y in enumerate((mat,GP[mat]%p,(GP[mat]-1)%p)):
   for k,u in enumerate((y,y[:,::-1])):
    h=((u[:,:-3]*-3+u[:,1:-2]*11-u[:,2:-1]*6-u[:,3:])%p==0).sum(1);obs[j*2+k]+=h[0];sim[:,j*2+k]+=h[1:]
 mu=sim.mean(0);sd=sim.std(0);o=(obs-mu)/sd;z=(sim-mu)/sd;print('control',name,'obs',obs.tolist(),'null means',mu.round(2).tolist(),'max z',o.max(),'family p',(1+sum(z.max(1)>=o.max()))/(B+1))
# Audio frame metadata only, not waveform.
print('audio frames',frames.shape,'columns unique counts',[len(np.unique(frames[:,i])) for i in range(frames.shape[1])]);pad=frames[:,1];delta=np.diff(frames[:,0]);print('frame byte lengths',dict(Counter(delta)),'padding counts',dict(Counter(pad)))
for lag in [29,49,70,280,761,871]:
 print('padding lag',lag,'agreement',int(sum(pad[1:-lag]==pad[1+lag:])),len(pad)-lag-1)
print('frame offset recurrence mod29',matches(frames[:,0]%p),'padding recurrence',matches(pad))
# A fixed additive LFSR is eliminated by its annihilator. Verify with the known p56 positive control, using the active rune clock only.
c=d[d.page==56].rune.to_numpy();assert len(c)==85 and c[56]==0
c=np.delete(c,56); plain=(c-K)%29
res=lambda x:(x[3:]+6*x[2:-1]-11*x[1:-2]+3*x[:-3])%29
print('annihilator equality synthetic',np.array_equal(res((plain+a[:84])%29),res(plain)),'actual p56',np.array_equal(res(c),res(plain)))
print('actual p56 residual agreement',int(sum(res(c)==res(plain))),len(res(c)))
# More general: any candidate plaintext under additive recurrence is uniquely determined by its first 3 key values and ciphertext, but no seed is selected by residual equality.
print('number nonzero seeds',p**3-1,'residual length',len(res(c)))
