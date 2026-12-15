"""Seeded-PRNG / hash-chain battery. Seeds = Unix times from Cicada's own PGP signatures (+ Jan-4/5 midnights).
Hypotheses: key stream restarts at each unsolved section and at each page. Decoder: interrupt+reroll-aware Viterbi
(deep/viterbi2.decode2), 4 sign/atbash conventions. Null: 400 uniform random keys scored in the same matrix."""
import sys, json, time, numpy as np, datetime, calendar
sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5/explore')
from viterbi2 import decode2
from common import all_sections
from gens import GENS
L=200; KL=L+90; NNULL=400
times=[r['t'] for r in json.load(open('pgp_times.json'))]
for y in [2012,2013,2014,2015,2016,2017]:
    for d in [4,5]: times.append(calendar.timegm((y,1,d,0,0,0)))
SEEDS=sorted(set(times))
def keymatrix():
    rows=[];labels=[]
    for g,f in GENS.items():
        for s in SEEDS: rows.append(f(s,KL)); labels.append((g,s))
    return np.array(rows),labels
def encrypt(p,k,rng):
    c=[];j=0;prev=-1
    for x in p:
        if x==0: c.append(0); prev=0; continue
        v=(x-k[j])%29; j+=1
        if v==prev and rng.random()<0.81: v=(x-k[j])%29; j+=1
        c.append(v); prev=v
    return np.array(c)
def score(c,K,null):
    best=[]
    for sign in (1,-1):
        for inv in (False,True):
            s=decode2(c[:L],np.vstack([K,null]),sign,inv)
            mu,sd=s[len(K):].mean(),s[len(K):].std()
            z=(s[:len(K)]-mu)/sd; nz=(s[len(K):]-mu)/sd
            best.append((z,nz.max(),sign,inv))
    return best
if __name__=="__main__":
    t0=time.time(); K,labels=keymatrix(); rng=np.random.default_rng(29)
    null=rng.integers(0,29,(NNULL,KL)); print(K.shape,'candidate keys',round(time.time()-t0),'s')
    secs=all_sections()
    # positive control: LP1 plaintext encrypted with one of the candidate streams
    p=[s for s in secs if s['name'].startswith('004')][0]['p']
    ti=labels.index(('glibc',1390117172)); c=encrypt(p[:L+20],K[ti],rng)
    r=score(c,K,null); z=r[0][0]
    print('CONTROL glibc/1390117172: true z=%.1f rank=%d | max other cand z=%.1f | max null z=%.1f'%(z[ti],(z>z[ti]).sum()+1,np.delete(z,ti).max(),r[0][1]))
    targets=[]
    for s in secs:
        if s['solved']: continue
        for pi,pg in enumerate(s['pages']):
            if len(pg)>=40: targets.append((s["name"],pi,pg if pi else s["c"]))
    out=[];allmax=[];nullmax=[]
    for name,pi,c in targets:
        for z,nm,sign,inv in score(np.asarray(c),K,null):
            i=int(z.argmax()); out.append(dict(target=f'{name}/p{pi}',sign=sign,inv=inv,z=float(z[i]),gen=labels[i][0],seed=labels[i][1]))
            allmax.append(z.max()); nullmax.append(nm)
        print(name,pi,'best z %.2f'%max(o['z'] for o in out[-4:]),round(time.time()-t0),'s',flush=True)
    out.sort(key=lambda o:-o['z'])
    print('\nTOP 10:'); [print(o) for o in out[:10]]
    print('overall best candidate z %.2f ; null keys best z per run: mean %.2f max %.2f'%(max(allmax),np.mean(nullmax),max(nullmax)))
    json.dump(dict(seeds=SEEDS,top=out[:50]),open('seed_battery.json','w'),indent=1)
