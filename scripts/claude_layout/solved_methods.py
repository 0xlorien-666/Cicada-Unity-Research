# Check which documented LP1 method reads each solved section (verification, not a key search).
import numpy as np,lp
S=lp.load(); LOGBI=np.load('/home/user/cic/logbi.npy')
def primes(n):
    out=[];k=2
    while len(out)<n:
        if all(k%q for q in out if q*q<=k): out.append(k)
        k+=1
    return out
P=primes(3000)
def sc(p):
    p=np.asarray(p); return float(LOGBI[p[:-1],p[1:]].mean()) if len(p)>1 else -9
def T(p): return ''.join(lp.LAT[i] for i in p)
def vig(c,key,skipF):
    out=[];j=0
    for x in c:
        if skipF and x==0: out.append(0); continue
        out.append((x-key[j%len(key)])%29); j+=1
    return out
def word(w): # latin key word to rune indices (greedy)
    import eng; return eng.translit(w)
M={'direct':lambda c:c,'atbash':lambda c:[28-x for x in c]}
for k in range(1,29): M[f'atbash+{k}']=(lambda k:lambda c:[(28-x+k)%29 for x in c])(k)
for kw in ['DIVINITY','FIRFUMFERENFE']:
    for sk in [0,1]: M[f'vig {kw} skipF={sk}']=(lambda kw,sk:lambda c:vig(c,word(kw),sk))(kw,sk)
for sk in [0,1]: M[f'phi(prime) skipF={sk}']=(lambda sk:lambda c:vig(c,[p-1 for p in P[:len(c)]],sk) if False else (lambda: (lambda out:out)(None))())(sk)
def phidec(c,sk):
    out=[];j=0
    for x in c:
        if sk and x==0: out.append(0); continue
        out.append((x-(P[j]-1))%29); j+=1
    return out
M['phi(prime) skipF=0']=lambda c:phidec(c,0); M['phi(prime) skipF=1']=lambda c:phidec(c,1)
for si in [0,1,2,3,4,5,6,16,17]:
    c=S[si]['runes']
    res=sorted(((sc(f(c)),n) for n,f in M.items()),reverse=True)
    best=res[0]; print(si,len(c),best[1],round(best[0],2),'next',res[1][1],round(res[1][0],2),'|',T(M[best[1]](c))[:50])
