"""How close is the solved Liber Primus to Liber AL? (1) shared word 4-grams/3-grams between LP1 plaintext and AL;
(2) verses of AL that match LP themes (key-word hits); (3) AL verses that give PAGE/LETTER instructions."""
import re,sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
AL=open('/home/claude/dl/crowley/liber_al.txt').read().split('The Comment')[0]
alw=re.findall(r"[a-z]+",AL.lower())
LPt=" ".join(lat(s["p"]) for s in all_sections() if s["solved"])
txt=[];lpw=[]
for d in sections():
    if not d["pages"]: continue
    from transposition_test import decrypt
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); p=decrypt(d,c)
    if p is None: continue
    # rebuild words with separators
    raw="".join(pg["text"] for pg in d["pages"]); k=0; cur=[];words=[]
    for ch in raw:
        if ch in A: cur.append(LAT[p[k]]); k+=1
        elif cur: words.append("".join(cur).lower()); cur=[]
    if cur: words.append("".join(cur).lower())
    lpw+=words
norm=lambda w:w.replace("v","u").replace("k","c").replace("q","c").replace("z","s")
alw2=[norm(w) for w in alw]; lpw2=lpw
for n in (4,3):
    A_=set(tuple(alw2[i:i+n]) for i in range(len(alw2)-n)); L_=[tuple(lpw2[i:i+n]) for i in range(len(lpw2)-n)]
    sh=sorted(set(" ".join(g) for g in L_ if g in A_)); print(f"shared word {n}-grams LP1 vs AL: {len(sh)}",sh[:25])
print("AL words:",len(alw),"| LP1 words:",len(lpw))
for kw in ("divin","circumference","primes","instar","emerge","sacred","koan","wisdom","self","star","number","cipher","key","letter","sheet","page"):
    print(f"  '{kw}': LP1 {sum(kw in w for w in lpw)} | AL {sum(kw in w for w in alw2)}")
