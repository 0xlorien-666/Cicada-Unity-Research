import numpy as np, sys
from depth3 import *
rng=np.random.default_rng(4); S={s['name']:s for s in all_sections()}
pa=np.asarray(S['003_a_koan']['p']); pb=np.asarray(S['004_the_loss_of_divinity']['p']); k=rng.integers(0,29,4000)
L=650
ca=strip(encrypt(pa[:L],k,rng)); cb=strip(encrypt(pb[:L],k,rng)); cb3=strip(encrypt(pb[:L],np.r_[rng.integers(0,29,7),k],rng))
nl=[both(ca,rng.permutation(cb),n=600,eps=0.05) for _ in range(6)]
print('L=600 same %.1f | offset7 %.1f | shuffled mean %.1f sd %.1f max %.1f'%(both(ca,cb,n=600,eps=0.05),both(ca,cb3,n=600,eps=0.05),np.mean(nl),np.std(nl),max(nl)))
