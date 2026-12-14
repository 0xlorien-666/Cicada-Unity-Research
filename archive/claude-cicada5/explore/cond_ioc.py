"""Covers EVERY cipher of the form c_i = F(p_i, c_{i-1}) with F a fixed table (ciphertext-autokey through any
S-box, any shift-by-previous, Möbius maps keyed by the previous rune...): then c_i given c_{i-1}=v is a fixed
substitution of English, so the conditional distribution has English IoC (~1.7). Independent key streams give ~1.0.
Also conditions on (c_{i-1} - c_{i-2}) and on c_{i-2} (lag-2 autokey).
Control: Loss of Divinity encrypted with a random 29x29 table F."""
from common import *
def cond_ioc(r,lagkey):
    keys=lagkey(r); vals=r[2:]; out=[]
    for v in range(29):
        x=vals[keys==v]
        if len(x)>30: h=np.bincount(x,minlength=29); out.append((h*(h-1)).sum()/(len(x)*(len(x)-1)/29))
    return np.mean(out)
LAGS={"given c[i-1]":lambda r:r[1:-1],"given c[i-2]":lambda r:r[:-2],"given c[i-1]-c[i-2]":lambda r:(r[1:-1]-r[:-2])%29}
SECS=all_sections(); rng=np.random.default_rng(11)
p=np.concatenate([s["p"] for s in SECS if s["solved"]])
T=np.array([rng.permutation(29) for _ in range(29)])     # random table: c_i = T[c_{i-1}][p_i]
c=np.empty_like(p); prev=0
for i,x in enumerate(p): c[i]=T[prev][x]; prev=c[i]
print("CONTROL (random autokey table on all solved plaintext, n=%d): raw IoC %.3f | "%(len(p),cond_ioc(c,lambda r:np.zeros(len(r)-2,int)))+
      " | ".join(f"{k} {cond_ioc(c,f):.3f}" for k,f in LAGS.items()))
U=np.concatenate([s["c"] for s in SECS if not s["solved"]])
print("UNSOLVED all (n=%d):"%len(U)," | ".join(f"{k} {cond_ioc(U,f):.3f}" for k,f in LAGS.items()))
null=[cond_ioc(rng.permutation(U),LAGS["given c[i-1]"]) for _ in range(50)]
print("shuffled unsolved, given c[i-1]: mean %.3f sd %.3f"%(np.mean(null),np.std(null)))
for s in SECS:
    if not s["solved"]: print(f"  {s['name'][:22]:22s}", " | ".join(f"{k} {cond_ioc(s['c'],f):.3f}" for k,f in LAGS.items()))
