"""Re-run of OUR seed batteries under the report's (independently re-verified) cipher form
c_u = c_{u-1} + GP(p_u) + s*X. Seeds: Cicada PGP signature times + Jan-4/5 midnights (64), book numbers/words
(seeds/book_seeds.py), 32 generators, key modulus 29 and 30-folded (29->0), s = +-1.
Targets: first 250 runes of every unsolved section and every unsolved page (restart hypotheses)."""
import sys, json, hashlib, time, calendar, numpy as np
sys.path.insert(0,'/home/claude/cicada5/seeds'); sys.path.insert(0,'/home/claude/cicada5')
for p in ['explore','ledger']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from gensm import GENS, fold30
from ddecode import ddecode, encrypt
from common import all_sections
from lp import GP
from gp import _eng_to_idx
import book_seeds_words as W
L=250; KL=L+70
times=[r['t'] for r in json.load(open('/home/claude/cicada5/seeds/pgp_times.json'))]
for y in range(2012,2018):
    for dd in (4,5): times.append(calendar.timegm((y,1,dd,0,0,0)))
H56=W.H56; cap=[c['rune'] for c in W.caps]
ints=[3301,1033,1440,384,409,761,167,1229,1031,1259,2262,3299,1595277641,29,13,5,56,57,58,1311,7,
      int(H56,16),int(H56[:8],16),int(H56[-8:],16),int(sum(GP[cap])),sum(cap),845145127,2050296079,1325734783]
for w in W.words:
    if any(ch.isalpha() for ch in w): ints.append(int(sum(GP[i] for i in _eng_to_idx(w.replace(' ','').replace(',','')))))
    ints.append(int.from_bytes(hashlib.sha256(w.encode()).digest()[:4],'big'))
seeds=sorted(set(times+ints)); STRG=[g for g in GENS if g.startswith('py_') or g.endswith('_str')]
rows=[];lab=[]
for m in (29,30):
    for g,f in GENS.items():
        for s in seeds: a=f(s,KL,m); rows.append(fold30(a) if m==30 else a); lab.append((g,m,s))
        if g in STRG:
            for w in W.words: a=f(w,KL,m); rows.append(fold30(a) if m==30 else a); lab.append((g,m,w))
K=np.array(rows); NN=400; null=np.random.default_rng(29).integers(0,29,(NN,KL)); KK=np.vstack([K,null])
print(K.shape,'streams',flush=True)
rng=np.random.default_rng(3); secs=all_sections()
p=np.asarray([s for s in secs if s['name'].startswith('004')][0]['p'])[:L]
ti=lab.index(('glibc',30,1390117172)); c=encrypt(p,K[ti],rng,zero=.03)
sc=ddecode(c,KK); z=(sc-sc[-NN:].mean())/sc[-NN:].std()
print('CONTROL glibc/30/1390117172: z %.1f rank %d next %.1f'%(z[ti],(z[:len(K)]>z[ti]).sum()+1,np.delete(z[:len(K)],ti).max()),flush=True)
tg=[]
for s in secs:
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        cc=np.asarray(pg if pi else s['c'])
        if len(cc)>=40: tg.append((f"{s['name']}/p{pi}",cc[:L]))
t0=time.time(); top=[]; Z=[]
for name,cc in tg:
    zz=[]
    for sign in (1,-1):
        sc=ddecode(cc,KK,sign); zz.append((sc-sc[-NN:].mean())/sc[-NN:].std())
    zz=np.max(zz,0); Z.append(zz); i=int(zz[:len(K)].argmax()); top.append((float(zz[i]),name,str(lab[i]),float(zz[-NN:].max())))
    print(f'{name:28s} best {zz[i]:.1f} {lab[i]} | null-row max {zz[-NN:].max():.1f}  [{time.time()-t0:.0f}s]',flush=True)
Z=np.array(Z); m=Z.mean(0); i=int(m[:len(K)].argmax())
print('best candidate mean-z over all targets: %.3f %s | random rows: mean %.3f sd %.3f max %.3f'%(m[i],lab[i],m[-NN:].mean(),m[-NN:].std(),m[-NN:].max()))
top.sort(reverse=True); json.dump(dict(top=top[:40],best_mean=[float(m[i]),str(lab[i])]),open('seed_battery_diff.json','w'),indent=1)
