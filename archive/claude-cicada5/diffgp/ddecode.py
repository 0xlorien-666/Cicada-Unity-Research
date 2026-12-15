"""Decoder for the report's cipher form  c_u = c_{u-1} + GP(p_u) + s*X_j  (mod 29), key pointer j.
Viterbi over key offset o (key index = u + o), vectorised over R candidate streams:
  normal step              : emission log(29 R(r)), r = d_u - s*K[u+o]
  re-draw (doublet rule)   : o -> o+1, allowed only if d_u - s*K[u+o+1] == -s*K[u+o]  (first draw would have doubled)
  non-consuming zero key   : o -> o-1, emission with X = 0, penalty log(1/30)
R = distribution of GP-prime residues mod 29 for English runes (forbidden residues 4,6,26,27,28 get a floor)."""
import sys, numpy as np
for p in ['explore','','ledger']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from gp import _eng_to_idx
from lp import GP
from wordfreq import top_n_list, word_frequency
U=np.ones(29)*1e-4
for w in top_n_list('en',30000):
    if w.isalpha():
        f=word_frequency(w,'en')
        for r in _eng_to_idx(w): U[r]+=f
U/=U.sum(); GPR=GP%29
Rres=np.full(29,1e-4)
for i in range(29): Rres[GPR[i]]+=U[i]
Rres/=Rres.sum(); EM=np.log(29*Rres)
def ddecode(c,K,sign=1,S=30,pen_rr=-0.2,pen_z=np.log(1/30)):
    c=np.asarray(c); n=len(c); Rn,KL=K.shape; d=(c[1:]-c[:-1])%29     # d for u=1..n-1
    off=np.arange(-S,S+1); O=len(off); NEG=-1e9
    sc=np.full((Rn,O),NEG); sc[:,S]=0.0
    def kat(idx):
        ok=(idx>=0)&(idx<KL); return K[:,np.clip(idx,0,KL-1)],ok
    for t,du in enumerate(d):
        u=t+1; base=u+off
        k0,ok0=kat(base); new=sc+EM[(du-sign*k0)%29]; new[:,~ok0]=NEG
        # re-draw: from offset o-1 (at u-1) to o: rejected key K[u+o-1], used key K[u+o]
        kr,okr=kat(base-1); cond=((du-sign*k0)%29)==((-sign*kr)%29)
        rr=np.full_like(sc,NEG); rr[:,1:]=sc[:,:-1]+EM[(du-sign*k0[:,1:])%29]+pen_rr
        rr[~cond]=NEG; rr[:,~(ok0&okr)]=NEG; new=np.maximum(new,rr)
        # non-consuming zero key: from offset o+1 to o
        zz=np.full_like(sc,NEG); zz[:,:-1]=sc[:,1:]+EM[du%29]+pen_z; new=np.maximum(new,zz)
        sc=new
    return sc.max(1)/max(len(d),1)
def encrypt(p,k,rng,sign=1,redraw=.845,zero=0.0):
    c=[int(rng.integers(29))];j=0
    for x in p[1:]:
        if rng.random()<zero: c.append((c[-1]+GP[x])%29); continue
        v=(c[-1]+GP[x]+sign*k[j])%29; j+=1
        if v==c[-1] and rng.random()<redraw: v=(c[-1]+GP[x]+sign*k[j])%29; j+=1
        c.append(v)
    return np.array(c)
if __name__=="__main__":
    from common import all_sections
    S={s['name']:s for s in all_sections()}; rng=np.random.default_rng(1)
    p=np.asarray(S['004_the_loss_of_divinity']['p'])[:250]
    K=rng.integers(0,29,(400,320)); 
    for zero in (0.0,0.03):
        c=encrypt(p,K[0],rng,zero=zero); s=ddecode(c,K)
        print(f'CONTROL zero-coin {zero}: true {s[0]:.3f} | random max {s[1:].max():.3f} mean {s[1:].mean():.3f} sd {s[1:].std():.3f}')
