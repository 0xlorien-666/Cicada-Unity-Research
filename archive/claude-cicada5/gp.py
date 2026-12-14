"""gp.py - Gematria Primus core: alphabet, parsing, cipher primitives, English scorer.
All arithmetic is mod 29 on rune *indices* (0..28)."""
import re, math, collections
RUNES = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
LAT = ["F","U","TH","O","R","C","G","W","H","N","I","J","EO","P","X","S","T","B","E","M","L","NG","OE","D","A","AE","Y","IA","EA"]
PRIMES = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
R2I = {r:i for i,r in enumerate(RUNES)}
N = 29
SRC = "/home/claude/dl/iddqd/liber-primus__transcription--master/liber-primus__transcription--master.txt"

def segments():
    """Return list of segments (split on '$'), each a list of rune indices, keeping word-separator info."""
    txt = open(SRC, encoding="utf-8").read()
    txt = txt.split("\n\n",1)[1] if txt.startswith("Delimiters") else txt
    out=[]
    for seg in txt.split("$"):
        runes=[R2I[c] for c in seg if c in R2I]
        if runes: out.append(runes)
    return out

def to_lat(idx): return "".join(LAT[i] for i in idx)

def sub_key(c, key, skip_f=None):
    """Vigenere-style decrypt p = c - k. key: iterable of ints (cycled/streamed).
    skip_f: positions where cipher rune F (idx 0) is left alone and key not advanced (LP convention)."""
    out=[]; k=iter(key)
    for x in c:
        if skip_f and x==0: out.append(0); continue
        out.append((x-next(k))%N)
    return out

def cycle(lst):
    while True:
        for v in lst: yield v

# ---------- English model in GP space ----------
def _eng_to_idx(word):
    w=word.upper().replace("Q","C").replace("K","C").replace("V","U").replace("Z","S")
    out=[];i=0
    order=["ING","TH","EO","NG","OE","AE","IA","IO","EA"]
    while i<len(w):
        for d in order:
            if w.startswith(d,i):
                if d=="ING": out+= [10,21]; i+=3
                else: out.append({"TH":2,"EO":12,"NG":21,"OE":22,"AE":25,"IA":27,"IO":27,"EA":28}[d]); i+=2
                break
        else:
            ch=w[i]; i+=1
            if ch in LAT: out.append(LAT.index(ch))
    return out

_Q=None
def quad_model():
    global _Q
    if _Q: return _Q
    from wordfreq import top_n_list, word_frequency
    cnt=collections.Counter()
    words=top_n_list("en",30000)
    stream=[]
    for w in words:
        if not w.isalpha(): continue
        f=word_frequency(w,"en"); reps=max(1,int(f*2e5))
        idx=_eng_to_idx(w)
        for _ in range(min(reps,200)): stream+=idx
    for j in range(len(stream)-3): cnt[tuple(stream[j:j+4])]+=1
    tot=sum(cnt.values()); floor=math.log10(0.01/tot)
    _Q=({k:math.log10(v/tot) for k,v in cnt.items()},floor)
    return _Q

def score(p):
    q,fl=quad_model(); s=0
    for j in range(len(p)-3): s+=q.get((p[j],p[j+1],p[j+2],p[j+3]),fl)
    return s/max(1,len(p)-3)

def ioc(p):
    c=collections.Counter(p); n=len(p)
    return sum(v*(v-1) for v in c.values())/(n*(n-1)/N) if n>1 else 0

def doubles(p): return sum(p[i]==p[i+1] for i in range(len(p)-1))/max(1,len(p)-1)

def primes_from(start=2):
    n=start
    while True:
        if n>1 and all(n%d for d in range(2,int(n**.5)+1)): yield n
        n+=1
def phi(n):
    r=n;m=n;d=2
    while d*d<=m:
        if m%d==0:
            while m%d==0:m//=d
            r-=r//d
        d+=1
    if m>1:r-=r//m
    return r
