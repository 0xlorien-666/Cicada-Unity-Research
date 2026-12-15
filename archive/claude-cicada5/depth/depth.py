"""KEY-REUSE ("depth") test — key-free. If two pages/sections were enciphered with the same key stream
(e.g. a PRNG restarted with the same seed), then c_A[i]-c_B[i+o] = p_A - p_B (mod 29) along an aligned path,
whose distribution Q(d)=sum_a U(a)U(a-d) is NOT uniform (Q(0) ~ sum U^2). Interrupts are removed by deleting
cipher F runes (plaintext F is unencrypted and does not advance the key); re-rolls shift the alignment by one,
so we use local alignment (Smith-Waterman style DP over offsets, shift penalty) scored by log(29 Q(d)).
Null: same pair with B shuffled. Control: two different LP1 plaintexts enciphered with one random key
(with interrupts and 81% re-roll applied independently to each)."""
import sys, numpy as np, json, itertools, time
for p in ['explore','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from common import all_sections
from gp import _eng_to_idx
from wordfreq import top_n_list, word_frequency
U=np.ones(29)*1e-3
for w in top_n_list('en',30000):
    if w.isalpha():
        f=word_frequency(w,'en')
        for r in _eng_to_idx(w): U[r]+=f
U[0]=0; U/=U.sum()
Q=np.array([sum(U[a]*U[(a-d)%29] for a in range(29)) for d in range(29)])
LL=np.log(29*Q)          # per-position log-likelihood ratio, aligned vs random
KL=(Q*LL).sum()
def strip(c): c=np.asarray(c); return c[c!=0]
def align(a,b,S=60,pen=2.5):
    """max local-alignment score of a vs b at offsets |o|<=S (b index = i+o), shifts cost pen."""
    n=len(a); off=np.arange(-S,S+1); H=np.zeros(len(off)); best=0.0
    for i in range(n):
        j=i+off; ok=(j>=0)&(j<len(b)); s=np.full(len(off),-50.0)
        s[ok]=LL[(a[i]-b[j[ok]])%29]
        sh=np.maximum(np.r_[-1e9,H[:-1]],np.r_[H[1:],-1e9])-pen
        H=np.maximum(0,np.maximum(H,sh)+s); best=max(best,H.max())
    return best
def zscore(a,b,rng,nnull=20,S=60):
    r=align(a,b,S); nl=[align(a,rng.permutation(b),S) for _ in range(nnull)]
    return r,(r-np.mean(nl))/np.std(nl),max(nl)
def encrypt(p,k,rng):
    c=[];j=0;prev=-1
    for x in p:
        if x==0: c.append(0); prev=0; continue
        v=(x-k[j])%29; j+=1
        if v==prev and rng.random()<0.81: v=(x-k[j])%29; j+=1
        c.append(v); prev=v
    return np.array(c)
if __name__=="__main__":
    print('Q(0)=%.4f vs 1/29=%.4f ; expected LLR per aligned rune %.4f nats'%(Q[0],1/29,KL))
    rng=np.random.default_rng(1); secs=all_sections(); S={s['name']:s for s in secs}
    k=rng.integers(0,29,4000)
    pa=np.asarray(S['003_a_koan']['p']); pb=np.asarray(S['004_the_loss_of_divinity']['p'])
    for L in (100,200,300):
        ca=strip(encrypt(pa[:L],k,rng)); cb=strip(encrypt(pb[:L],k,rng))
        r,z,mx=zscore(ca,cb,rng); print(f'CONTROL same key, {L} runes each: score {r:.1f} z={z:.1f} (null max {mx:.1f})')
        cb2=strip(encrypt(pb[:L],rng.integers(0,29,4000),rng)); r,z,mx=zscore(ca,cb2,rng)
        print(f'CONTROL different keys, {L}: score {r:.1f} z={z:.1f}')
    # LP2 targets: every unsolved page, all pairs (incl. across sections); first 300 runes of each
    pages=[]
    for s in secs:
        if s['solved']: continue
        for pi,pg in enumerate(s['pages']):
            if len(pg)>=60: pages.append((f"{s['name'][:14]}/p{pi}",strip(pg)[:300]))
    print(len(pages),'pages ->',len(pages)*(len(pages)-1)//2,'pairs',flush=True)
    res=[];t0=time.time()
    for (na,a),(nb,b) in itertools.combinations(pages,2):
        r=align(a,b); res.append((r,na,nb))
    sc=np.array([x[0] for x in res])
    # global null: same pairs with one side shuffled once
    nul=np.array([align(a,rng.permutation(b)) for (na,a),(nb,b) in itertools.combinations(pages,2)])
    print(f'done {time.time()-t0:.0f}s')
    print('real pairs : mean %.2f sd %.2f max %.2f'%(sc.mean(),sc.std(),sc.max()))
    print('shuffled   : mean %.2f sd %.2f max %.2f'%(nul.mean(),nul.std(),nul.max()))
    from scipy.stats import mannwhitneyu
    print('real > shuffled? Mann-Whitney p=%.3g'%mannwhitneyu(sc,nul,alternative='greater').pvalue)
    for r,na,nb in sorted(res,reverse=True)[:8]: print(f'{r:6.2f} {na} x {nb}  (pairs above it in null: {(nul>=r).mean():.4f})')
    json.dump(dict(top=[(float(r),a,b) for r,a,b in sorted(res,reverse=True)[:30]],null_max=float(nul.max())),open('depth.json','w'),indent=1)
