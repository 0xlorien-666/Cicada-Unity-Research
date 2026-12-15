"""Independent check of the supplied LP2 report's core claims (our own loader and code):
 (1) cipher form c_i = c_{i-1} + GP(p_i) + X_i (mod 29)  ->  d_i = c_i - c_{i-1} = GP(p_i) + X_i
 (2) U15 (Mobius, 1903 runes) delay line X_u = X_{u-28} + 24 for u mod 80 in [8,36), u counted from the first
     heading rune.
Under (1)+(2): e_u = d_u - d_{u-28} - 24 = GP(p_u) - GP(p_{u-28}) (mod 29), whose distribution under English letters
is D(e) = sum_r R(r) R(r-e), R = English distribution of GP-prime residues. LLR = sum log(29 D(e_u)).
We compute the LLR for EVERY lag 1..60 and shift 0..28 over the whole section (no frame), then with the claimed frame,
and compare against the same statistic under the plain Vigenere form (e = c_u - c_{u-L} - s, letter-index differences)."""
import sys, numpy as np
for p in ['explore','','ledger']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from common import all_sections
from gp import _eng_to_idx
from lp import GP
from wordfreq import top_n_list, word_frequency
U=np.ones(29)*1e-4
for w in top_n_list('en',30000):
    if w.isalpha():
        f=word_frequency(w,'en')
        for r in _eng_to_idx(w): U[r]+=f
U/=U.sum()
R=np.zeros(29)
for i in range(29): R[GP[i]%29]+=U[i]
D=np.array([sum(R[r]*R[(r-e)%29] for r in range(29)) for e in range(29)]); LLd=np.log(29*D)
Dv=np.array([sum(U[r]*U[(r-e)%29] for r in range(29)) for e in range(29)]); LLv=np.log(29*Dv)
if __name__=='__main__':
    exec(compile("""sec={s['name']:s for s in all_sections()}['010_mobius']; c=np.asarray(sec['c']); n=len(c)
d=(c[1:]-c[:-1])%29; d=np.r_[0,d]           # d_u defined for u>=1
def llr(L,s,mask=None,form='diff'):
    u=np.arange(L+1,n)
    if mask is not None: u=u[mask(u)]
    if form=='diff': e=(d[u]-d[u-L]-s)%29; return LLd[e].sum(),len(u)
    e=(c[u]-c[u-L]-s)%29; return LLv[e].sum(),len(u)
print('P(same GP residue)=%.4f vs 1/29=%.4f'%(D[0],1/29))
for form in ['diff','vig']:
    T=np.array([[llr(L,s,form=form)[0] for s in range(29)] for L in range(1,61)])
    z=(T-T.mean())/T.std(); L,s=np.unravel_index(T.argmax(),T.shape)
    print(f'[{form}] whole section, all 60x29 (lag,shift): best lag {L+1} shift {s}  LLR {T.max():.1f}  z {z.max():.1f} | (28,24): LLR {T[27,24]:.1f} z {z[27,24]:.1f} rank {(T>T[27,24]).sum()+1}/{T.size}')
frame=lambda u:(u%80>=8)&(u%80<36)
v,m=llr(28,24,frame); nl=[llr(28,s,frame)[0] for s in range(29) if s!=24]
print(f'claimed frame u%80 in [8,36): {m} pairs, LLR {v:.1f}; other shifts mean {np.mean(nl):.1f} sd {np.std(nl):.1f} -> z {(v-np.mean(nl))/np.std(nl):.1f}')
offf=lambda u:~((u%80>=8)&(u%80<36))
v2,m2=llr(28,24,offf); print(f'outside the frame: {m2} pairs, LLR {v2:.1f}')
# frame phase scan: which 28-wide window of the 80-cycle carries the signal?
ph=[llr(28,24,lambda u,a=a:((u-a)%80)<28)[0] for a in range(80)]
print('best phase start (u mod 80):',int(np.argmax(ph)),'LLR %.1f; claimed 8 -> %.1f; median %.1f'%(max(ph),ph[8],np.median(ph)))
""",'v','exec'))
