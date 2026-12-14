"""Same 32 generators as seed_battery.py, seeded with numbers and words FROM THE BOOK instead of timestamps:
book numbers, the page-56 hash (as integer and hex string), the red drop-cap rune string (index and Latin forms),
LP1 keys and section/heading words. Integer-only generators get ints (strings mapped to their Gematria prime sum
and to the first 4 bytes of their SHA-256); string-capable generators also get the raw strings."""
import sys, json, hashlib, numpy as np, time
from seed_battery import score, encrypt, L, KL, NNULL, all_sections
from gens import GENS
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT, GP
H56='36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'
caps=json.load(open('/home/claude/cicada5/red/redcaps.json'))
cap_lat=''.join(LAT[c['rune']] for c in caps); cap_idx=[c['rune'] for c in caps]
words=['DIVINITY','CIRCUMFERENCE','PRIMES','PRIME','CICADA','CICADA3301','3301','LIBERPRIMUS','LIBER PRIMUS','INSTAR',
 'EMERGENCE','PARABLE','AN END','ANEND','KOAN','WELCOME','WISDOM','PILGRIM','INSTRUCTION','THE LOSS OF DIVINITY',
 'A WARNING','SOME WISDOM','AN INSTRUCTION','TOTIENT','DEEP WEB','MOBIUS','MAYFLY','SPIRAL','BRANCHES','HOLLOW',
 'CUNEIFORM','WINGTREE','SELF','CONSUMPTION','ENLIGHTENMENT','TRUTH','SHED','CIRCUMFERENCE DIVINITY',
 cap_lat, cap_lat.lower(), ','.join(map(str,cap_idx)), H56, H56.upper()]
ints=[3301,1033,1440,384,409,761,167,1229,1031,1259,2262,3299,1595277641,29,13,5,56,57,58,1311,7,
      int(H56,16), int(H56[:8],16), int(H56[-8:],16), sum(GP[cap_idx]), sum(cap_idx)]
def gsum(w):
    from gp import _eng_to_idx
    return int(sum(GP[i] for i in _eng_to_idx(w.replace(' ','').replace(',','')) )) if any(ch.isalpha() for ch in w) else 0
sys.path.insert(0,'/home/claude/cicada5')
for w in words:
    g=gsum(w)
    if g: ints.append(g)
    ints.append(int.from_bytes(hashlib.sha256(w.encode()).digest()[:4],'big'))
ints=sorted(set(ints))
STRG=[g for g in GENS if g.startswith('py_') or g.endswith('_str')]
rows=[];labels=[]
for g,f in GENS.items():
    for s in ints: rows.append(f(s,KL)); labels.append((g,s))
    if g in STRG:
        for w in words: rows.append(f(w,KL)); labels.append((g,w))
K=np.array(rows); print(K.shape,'candidate streams',flush=True)
rng=np.random.default_rng(29); null=rng.integers(0,29,(NNULL,KL)); secs=all_sections()
p=[s for s in secs if s['name'].startswith('004')][0]['p']; ti=labels.index(('sha256_ctr_str','DIVINITY'))
c=encrypt(p[:L+20],K[ti],rng); z=score(c,K,null)[0][0]
print('CONTROL sha256_ctr_str/"DIVINITY": z=%.1f rank %d, next %.1f'%(z[ti],(z>z[ti]).sum()+1,np.delete(z,ti).max()),flush=True)
Z=[];t0=time.time();top=[]
for s in secs:
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        cc=np.asarray(pg if pi else s['c'])
        if len(cc)<40: continue
        r=score(cc,K,null); zz=np.max([x[0] for x in r],0); Z.append(zz)
        i=int(zz.argmax()); top.append((float(zz[i]),f"{s['name']}/p{pi}",labels[i]))
Z=np.array(Z); m=Z.mean(0); i=int(m.argmax())
top.sort(reverse=True,key=lambda x:x[0])
print(f'{len(Z)} targets, {time.time()-t0:.0f}s'); [print(t) for t in top[:6]]
print('best mean-z over all pages:',labels[i],'%.3f'%m[i],'(random-stream reference from timestamp run: mean 1.022, sd 0.103, max of 300 = 1.342)')
json.dump(dict(top=[(a,b,str(c)) for a,b,c in top[:30]],best_mean=[str(labels[i]),float(m[i])]),open('book_seeds.json','w'),indent=1)
