"""Formula / number-theory keys re-run under the verified form c_u = c_{u-1} + GP(p_u) + s*X.
Sets: (a) streams.py: 841 linear keys a*i+b (offset 0), 49 others (primes, phi(p), Fibonacci, Lucas, digits of
pi/e/sqrt5/golden, powers, figurate, 3301...) at start offsets 0..199; (b) the ladder families (phi^k(p), sigma,
phi(p+1), lambda, primitive roots, prime-indexed primes, gaps, (p-1)^2, cumulative phi, phi(p)) starting at prime
#0..299, values mod 29 and mod 30 folded. Targets: start of every unsolved section and page (250 runes)."""
import sys, time, json, numpy as np, sympy
sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/explore')
from streams import all_streams
from ddecode import ddecode, encrypt
from common import all_sections
L=250; KL=L+70; rows=[]; lab=[]
S=all_streams()
for k,v in S.items():
    v=np.asarray(v)%29
    for o in ([0] if k.startswith('lin') else range(200)):
        rows.append(v[o:o+KL]); lab.append(f'{k} @{o}')
NS=300; pr=np.array(list(sympy.primerange(2,200000))); base=pr[:NS+KL+1]; phi=lambda x:int(sympy.totient(int(x)))
f2=np.array([phi(p-1) if p>2 else 1 for p in base])
fam={'phi(p)':base-1,'p':base,'phi^2(p)':f2,'phi^3(p)':np.array([phi(x) for x in f2]),'sigma(p)':base+1,
     'phi(p+1)':np.array([phi(p+1) for p in base]),'lambda(p-1)':np.array([int(sympy.reduced_totient(int(p-1))) if p>2 else 1 for p in base]),
     'primroot':np.array([int(sympy.primitive_root(int(p))) for p in base]),'p_(p_n)':pr[base-1],'gap':np.diff(pr[:NS+KL+2]),
     '(p-1)^2':(base-1)**2,'cumphi':np.cumsum(base-1),'GPcycle':np.resize(np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]),NS+KL)}
for f,a in fam.items():
    for m in (29,30):
        b=np.asarray(a)%m
        if m==30: b=np.where(b==29,0,b)
        for s0 in range(NS): rows.append(b[s0:s0+KL]); lab.append(f'{f} mod{m} from #{s0}')
K=np.array(rows,dtype=np.int64); NN=400; null=np.random.default_rng(29).integers(0,29,(NN,KL)); KK=np.vstack([K,null])
print(K.shape,flush=True)
secs=all_sections(); rng=np.random.default_rng(4)
p=np.asarray([s for s in secs if s['name'].startswith('004')][0]['p'])[:L]
ti=lab.index('phi^2(p) mod30 from #37'); c=encrypt(p,K[ti],rng,zero=.03); sc=ddecode(c,KK); z=(sc-sc[-NN:].mean())/sc[-NN:].std()
print('CONTROL phi^2(p) mod30 #37: z %.1f rank %d next %.1f'%(z[ti],(z[:len(K)]>z[ti]).sum()+1,np.delete(z[:len(K)],ti).max()),flush=True)
tg=[(f"{s['name']}/p{pi}",np.asarray(pg if pi else s['c'])[:L]) for s in secs if not s['solved'] for pi,pg in enumerate(s['pages']) if len(pg)>=40]
top=[];Z=[];t0=time.time()
for name,cc in tg:
    zz=np.max([(lambda sc:(sc-sc[-NN:].mean())/sc[-NN:].std())(ddecode(cc,KK,sg)) for sg in (1,-1)],0); Z.append(zz)
    i=int(zz[:len(K)].argmax()); top.append((float(zz[i]),name,lab[i]))
    print(f'{name:28s} best {zz[i]:.1f} {lab[i]} | null max {zz[-NN:].max():.1f} [{time.time()-t0:.0f}s]',flush=True)
Z=np.array(Z); m=Z.mean(0); i=int(m[:len(K)].argmax())
print('best mean-z: %.3f %s | random rows mean %.3f sd %.3f max %.3f'%(m[i],lab[i],m[-NN:].mean(),m[-NN:].std(),m[-NN:].max()))
top.sort(reverse=True); print('TOP:'); [print(t) for t in top[:6]]
json.dump(dict(top=top[:40]),open('formula_diff.json','w'),indent=1)
