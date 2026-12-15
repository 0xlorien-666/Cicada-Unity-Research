"""Password-style decryption attempts on wisdom/folly (3,368 bytes = 421 x 8: fits an 8-byte block cipher or a
stream cipher; NOT a whole number of AES blocks). Candidate passphrases from Cicada texts/numbers.
Key derivation: OpenSSL EVP_BytesToKey (md5 / sha1 / sha256, no salt - there is no 'Salted__' header) and raw
hash-of-phrase keys. Ciphers: 3DES, Blowfish, CAST5, DES-like (via 3DES with K1=K2=K3), IDEA? (not available),
in CBC/ECB (require valid PKCS#7 padding) and CFB/OFB; RC4; AES-128/256 in CTR/OFB/CFB.
Success = output with a file signature, or >75% printable, or entropy < 6.5 bits/byte."""
import hashlib, math, itertools, collections, warnings
warnings.filterwarnings("ignore")
from cryptography.hazmat.primitives.ciphers import Cipher, algorithms, modes
from cryptography.hazmat.decrepit.ciphers.algorithms import TripleDES, Blowfish, CAST5, ARC4
W=open('wisdom','rb').read()
def evp(p,kl,il,h):
    d=b'';prev=b''
    while len(d)<kl+il: prev=hashlib.new(h,prev+p).digest(); d+=prev
    return d[:kl],d[kl:kl+il]
def ent(x): c=collections.Counter(x); return -sum(v/len(x)*math.log2(v/len(x)) for v in c.values())
MAG=[b'\x89PNG',b'\xff\xd8\xff',b'GIF8',b'PK\x03\x04',b'\x1f\x8b\x08',b'BZh',b'-----',b'ID3',b'%PDF',b'\x7fELF',b'Salted__',b'#!/']
def good(x):
    pr=sum(32<=c<127 or c in (9,10,13) for c in x)/len(x)
    return any(x.startswith(m) for m in MAG) or pr>0.75 or ent(x)<6.5, pr
base="""divinity circumference instar emergence parable pilgrim primus liber primus cicada koan wisdom folly sacred totient primes
mobius hermes adept enlightenment shadows consumption preservation adherence self-reliance agrippa mabinogion thelema welcome
the key is all around you|good luck|3301|1033|1231507051321|761|the instar emergence|instar emergence|question all things|
you can't see the forest when you're looking at the trees|forest|trees|the forest|the trees|epiphany|a warning|some wisdom|
an instruction|the loss of divinity|an end|believe nothing from this book|tunneling to the surface|shed our own circumferences|
find the divinity within and emerge|we are looking for highly intelligent individuals|hello|liber|primes are sacred|
the primes are sacred|the totient function is sacred|all things should be encrypted|know this|koan|deep web|darknet|
tc|box|tinycore|cicada3301|cicada 3301|3301cicada|560|560.13|560.17|_560.00|118818811|1183811|1595277641|845145127|509|503|
xsxnaksict6egxkq|emiwp4muu2ktwknf|ecclesiastes|madness and folly|wisdom and folly|wisdomfolly|follywisdom|
the road of excess leads to the palace of wisdom|if the fool would persist in his folly he would become wise|blake|
marriage of heaven and hell|proverbs of hell|gematria|gematria primus|runes|rune|futhorc|7a35090f|beware false paths|
verify pgp|circumferences|emerge|within|divine|aethereal|buffers|void|carnal|obscura|form|analog|mournful|cabal|parable"""
words=set()
for w in base.replace("\n"," ").replace("|"," | ").split(" | "):
    for x in w.split(" ") + [w]:
        x=x.strip()
        if x: words|={x,x.upper(),x.capitalize(),x.replace(" ",""),x.upper().replace(" ","")}
words=sorted(words); print("passphrases:",len(words))
CIPH8={"3DES":(TripleDES,24),"Blowfish":(Blowfish,16),"CAST5":(CAST5,16),"DES(as 3DES k1=k2=k3)":(TripleDES,8)}
hits=[];tried=0
for pw in words:
    P=pw.encode()
    for h in ("md5","sha1","sha256"):
        for nm,(alg,kl) in CIPH8.items():
            k,iv=evp(P,kl,8,h); kk=(k*3)[:24] if nm.startswith("DES") else k
            for mn,mode in (("cbc",modes.CBC(iv)),("cbc0",modes.CBC(b'\0'*8)),("ecb",modes.ECB()),("cfb",modes.CFB(iv)),("ofb",modes.OFB(iv))):
                x=Cipher(alg(kk),mode).decryptor().update(W); tried+=1
                if mn in ("cbc","cbc0","ecb"):
                    pad=x[-1]
                    if not(1<=pad<=8 and x[-pad:]==bytes([pad])*pad): continue
                ok,pr=good(x)
                if ok: hits.append((pw,h,nm,mn,pr,x[:40]))
        for kl in (16,32):
            k,iv=evp(P,kl,16,h)
            for mn,mode in (("ctr",modes.CTR(iv)),("ofb",modes.OFB(iv)),("cfb",modes.CFB(iv))):
                x=Cipher(algorithms.AES(k),mode).decryptor().update(W); tried+=1; ok,pr=good(x)
                if ok: hits.append((pw,h,f"AES{kl*8}",mn,pr,x[:40]))
        for key in (hashlib.new(h,P).digest()[:16],hashlib.new(h,P).digest()[:5]):
            x=Cipher(ARC4(key),mode=None).decryptor().update(W); tried+=1; ok,pr=good(x)
            if ok: hits.append((pw,h,"RC4",'',pr,x[:40]))
print("decryptions tried:",tried,"| hits:",len(hits)); [print(h) for h in hits[:10]]
