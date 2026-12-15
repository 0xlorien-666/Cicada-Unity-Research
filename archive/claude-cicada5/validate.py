"""Sanity check: reproduce known solves so the pipeline is trustworthy."""
from gp import *
S=segments(); print("segments:",len(S),[len(s) for s in S])
inv=lambda s:[28-x for x in s]
print("0.0 invert :",to_lat(inv(S[0]))[:60], round(score(inv(S[0])),3))
div=[23,10,1,10,9,10,16,26]
p=sub_key(S[1],cycle(div),skip_f=True);print("0.1 divinity:",to_lat(p)[:60],round(score(p),3))
# 0.1 key is applied how? try p=c+k too
p2=[(28-x) for x in S[1]]
p=sub_key(p2,cycle(div),skip_f=False);print("0.1 inv-div:",to_lat(p)[:60],round(score(p),3))
p=sub_key(S[16],(phi(q) for q in primes_from()),skip_f=True);print("0.16 phi(p):",to_lat(p)[:60],round(score(p),3))
print("random baseline:",round(score(S[20]),3),"ioc",round(ioc(S[20]),3),"doubles",round(doubles(S[20]),4))
