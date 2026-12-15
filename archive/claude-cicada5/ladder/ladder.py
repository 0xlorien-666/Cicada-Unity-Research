"""'Ladder' extrapolation from the end of the book backwards:
  p57 = plaintext (depth 0, no key)   p56 = phi(p_n) key (depth 1)   -> p55/p54 = depth 2/3 ?
Families of prime-indexed keys (start at ANY prime index 0..1999, ascending and descending):
  phi^2(p)=phi(p-1), phi^3(p), phi^4(p) (iterated totient), sigma(p)=p+1, phi(p+1), Carmichael lambda(p-1),
  smallest primitive root of p, prime-indexed primes p_{p_n} and phi of them, prime gaps, (p-1)^2, cumulative phi(p).
Also English running keys from pages 56/57 plaintext and 56 ciphertext, at any offset, forwards/backwards.
Decoder: interrupt + reroll aware Viterbi. Controls: real page 56 (depth-1) and a synthetic depth-2 page."""
import sys,time,numpy as np,sympy
for p in ['explore','deep','','ledger']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from viterbi2 import decode2
from lp import lp2_pages
from common import all_sections
P=lp2_pages(); L=320; NS=2000
pr=[int(x) for x in sympy.primerange(2,400000)]; pr=np.array(pr)
phi=lambda x:int(sympy.totient(int(x)))
base=pr[:NS+L+1]
fam={}
f2=np.array([phi(p-1) if p>2 else 1 for p in base]); fam['phi^2(p)']=f2
fam['phi^3(p)']=np.array([phi(x) for x in f2]); fam['phi^4(p)']=np.array([phi(phi(x)) for x in f2])
fam['sigma(p)=p+1']=base+1; fam['phi(p+1)']=np.array([phi(p+1) for p in base])
fam['lambda(p-1)']=np.array([int(sympy.reduced_totient(int(p-1))) if p>2 else 1 for p in base])
fam['primroot(p)']=np.array([int(sympy.primitive_root(int(p))) for p in base])
fam['p_(p_n)']=pr[base-1]; fam['phi(p_(p_n))']=pr[base-1]-1
fam['gap']=np.diff(pr[:NS+L+2]); fam['(p-1)^2']=(base-1)**2; fam['cum phi(p)']=np.cumsum(base-1)
fam['phi(p) [control family]']=base-1
rows=[];names=[]
for f,a in fam.items():
    a=np.asarray(a)%29
    for s in range(NS):
        rows.append(a[s:s+L]); names.append(f'{f} asc #{s}')
        if s>=1:
            d=a[max(0,s-L+1):s+1][::-1]; rows.append(np.pad(d,(0,L-len(d)),constant_values=1)); names.append(f'{f} desc #{s}')
secs={s['name']:s for s in all_sections()}
for nm in ['016_an_end','017_parable']:
    t=np.asarray(secs[nm]['p']); c=np.asarray(secs[nm]['c'])
    for src,lab in [(t,'pt'),(c,'ct')]:
        for rev in (False,True):
            x=src[::-1] if rev else src
            for o in range(0,len(x)):
                r=np.resize(np.r_[x[o:],x[:o]],L); rows.append(r); names.append(f'{nm} {lab}{" rev" if rev else ""} off{o}')
K=np.array(rows,dtype=np.int64); print('keys',len(K),flush=True)
def best(c,top=3):
    out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=np.zeros(len(K))
            for a in range(0,len(K),15000): sc[a:a+15000]=decode2(c[:260],K[a:a+15000],sign,inv)
            for i in np.argsort(-sc)[:top]: out.append((round(float(sc[i]),3),names[i],sign,inv))
    return sorted(out,reverse=True)[:top]
t0=time.time()
# synthetic depth-2 control: LP1 text encrypted with phi^2(p) from prime #37, interrupts + 81% reroll
rng=np.random.default_rng(5); pt=np.asarray(secs['004_the_loss_of_divinity']['p'])[:260]; k=fam['phi^2(p)'][37:]%29
c=[];j=0;prev=-1
for x in pt:
    if x==0: c.append(0); prev=0; continue
    v=(x-k[j])%29; j+=1
    if v==prev and rng.random()<0.81: v=(x-k[j])%29; j+=1
    c.append(v); prev=v
print('CONTROL synthetic phi^2 #37:',best(np.array(c))[:2],f'[{time.time()-t0:.0f}s]',flush=True)
print('CONTROL page 56:',best(P[56]['runes'])[:2],f'[{time.time()-t0:.0f}s]',flush=True)
for nm,c in [('p54',P[54]['runes']),('p55',P[55]['runes']),('p55+54',np.r_[P[55]['runes'],P[54]['runes']]),('p54 reversed',P[54]['runes'][::-1].copy())]:
    print(f'{nm:14s}',best(np.asarray(c)),f'[{time.time()-t0:.0f}s]',flush=True)
