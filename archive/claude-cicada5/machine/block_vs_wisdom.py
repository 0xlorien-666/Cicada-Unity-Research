"""Branch: two unexplained binary objects meet. The LP2 p49-51 base-60 block (256 bytes; 256 = RC4's maximum key
length, and 2048 bits) as KEY MATERIAL for the 2013 /tmp/wisdom (=folly) file (3,368 bytes = 421 x 8, block-cipher
sized). Layouts x key derivations x ciphers x modes; success = magic bytes, >75% printable or entropy < 6.5.
Positive controls: text encrypted with three of the tested constructions must be found."""
import sys, re, json, zipfile, hashlib, itertools, collections, math, numpy as np
from cryptography.hazmat.primitives.ciphers import Cipher, algorithms, modes
from cryptography.hazmat.decrepit.ciphers.algorithms import TripleDES, Blowfish, CAST5, ARC4
sys.path.insert(0,'/home/claude/cicada5/y2013')
import importlib.util
spec=importlib.util.spec_from_file_location('wc','/home/claude/cicada5/y2013/wisdom_crack.py')
src=open('/home/claude/cicada5/y2013/wisdom_crack.py').read(); src=src[src.index('def evp'):src.index('base=')]
import hashlib, math, collections
ns={'hashlib':hashlib,'math':math,'collections':collections}; exec(src,ns); evp,ent,good=ns['evp'],ns['ent'],ns['good']
z=zipfile.ZipFile('/mnt/user-data/uploads/cicada_tools-main.zip')
P={p['number']:p['text'] for n in sorted(x for x in z.namelist() if x.endswith('section.json'))[7:] for p in json.loads(z.read(n))['pages']}
A='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwx'
rows=[l.split() for i in (49,50,51) for l in P[i].splitlines() if re.fullmatch(r'(?:[0-9A-Za-z]{2}\s+){7}[0-9A-Za-z]{2}',l.strip())]
v=np.array([A.index(t[0])*60+A.index(t[1]) for r in rows for t in r]); assert len(v)==256 and v.sum()==33006
M=v.reshape(32,8)
LAY={'rowmajor':M.ravel(),'transposed':M.T.ravel(),'reversed':M.ravel()[::-1],'rows_reversed':M[::-1].ravel(),
     'cols_reversed':M[:,::-1].ravel(),'boustrophedon':np.concatenate([r if i%2==0 else r[::-1] for i,r in enumerate(M)]),
     'p49':M[:10].ravel(),'p50':M[10:23].ravel(),'p51':M[23:].ravel()}
LAY={k:bytes(int(x) for x in a) for k,a in LAY.items()}
W=open('/home/claude/dl/iso2013/initrd/tmp/wisdom','rb').read()
print('block sha256',hashlib.sha256(LAY['rowmajor']).hexdigest()[:16],'| wisdom',len(W),'bytes, entropy %.3f'%ent(W))
class RC4K:
    def __init__(s,k): s.k=k
def rc4(k,data):
    S=list(range(256)); j=0
    for i in range(256): j=(j+S[i]+k[i%len(k)])&255; S[i],S[j]=S[j],S[i]
    i=j=0; out=bytearray()
    for c in data:
        i=(i+1)&255; j=(j+S[i])&255; S[i],S[j]=S[j],S[i]; out.append(c^S[(S[i]+S[j])&255])
    return bytes(out)
def keys(b):
    yield 'raw',b
    for h in ('md5','sha1','sha256','sha512'): yield h,hashlib.new(h,b).digest()
    yield 'hex',b.hex().encode()
def trials(blob):
    for lay,b in LAY.items():
        for kd,k in keys(b):
            if kd=='raw' or kd=='hex': 
                yield (lay,kd,'RC4'),('stream',RC4K(k[:256]))
                yield (lay,kd,'RC4-drop768'),('stream768',RC4K(k[:256]))
                yield (lay,kd,'XOR-repeat'),('xor',RC4K(k))
            for name,alg,kl,bs in [('AES128',algorithms.AES,16,16),('AES256',algorithms.AES,32,16),('BF56',Blowfish,56,8),
                                   ('BF16',Blowfish,16,8),('3DES',TripleDES,24,8),('CAST5',CAST5,16,8)]:
                if len(k)<kl: continue
                kk=k[:kl]; rest=(b+b)[kl:kl+bs] if kd=='raw' else hashlib.sha256(k).digest()[:bs]
                for ivn,iv in [('zero',bytes(bs)),('next',rest),('prefix',None)]:
                    for mn in (['ECB'] if ivn=='zero' else [])+['CBC','CFB','OFB']+(['CTR'] if bs==16 else []):
                        yield (lay,kd,f'{name}-{mn}-{ivn}'),('block',alg,kk,mn,iv,bs)
        for h in ('md5','sha256'):
            for name,alg,kl,bs in [('AES256',algorithms.AES,32,16),('3DES',TripleDES,24,8),('BF16',Blowfish,16,8),('CAST5',CAST5,16,8)]:
                k,iv=evp(b,kl,bs,h); yield (lay,'evp-'+h,f'{name}-CBC'),('block',alg,k,'CBC',iv,bs)
def run(spec,blob):
    if spec[0]=='stream': return rc4(spec[1].k,blob)
    if spec[0]=='stream768': return rc4(spec[1].k,bytes(768)+blob)[768:]
    if spec[0]=='xor': k=spec[1].k; return bytes(c^k[i%len(k)] for i,c in enumerate(blob))
    _,alg,k,mn,iv,bs=spec
    data=blob
    if iv is None: iv,data=blob[:bs],blob[bs:]
    m={'ECB':modes.ECB(),'CBC':modes.CBC(iv),'CFB':modes.CFB(iv),'OFB':modes.OFB(iv),'CTR':modes.CTR(iv) if bs==16 else None}[mn]
    if mn in ('ECB','CBC') and len(data)%bs: return b''
    return Cipher(alg(k),m).decryptor().update(data)
def encrypt(spec,pt):
    if spec[0]=='stream': return rc4(spec[1].k,pt)
    _,alg,k,mn,iv,bs=spec
    m={'CBC':modes.CBC(iv),'OFB':modes.OFB(iv)}[mn]; return Cipher(alg(k),m).encryptor().update(pt)
# positive controls
pt=(b'Welcome pilgrim. The path is long but the reward is great. '*60)[:3360]
allt=list(trials(W)); print(len(allt),'decryption trials')
ctrl=[t for t in allt if t[0] in [('rowmajor','raw','RC4'),('transposed','sha256','AES256-CBC-next'),('p50','evp-md5','3DES-CBC')]]
for lab,spec in ctrl:
    ct=encrypt(spec,pt); out=run(spec,ct); print('CONTROL',lab,'found' if good(out)[0] else 'MISSED')
hits=[];best=(9,None)
for lab,spec in trials(W):
    try: out=run(spec,W)
    except Exception as e: continue
    if not out: continue
    g,pr=good(out); e=ent(out)
    if e<best[0]: best=(e,lab)
    if g: hits.append((lab,pr,e,out[:40]))
print('hits:',len(hits)); [print(h) for h in hits[:10]]
print('lowest output entropy %.3f at %s (wisdom itself %.3f; a random 3,368-byte file ~7.94)'%(best[0],best[1],ent(W)))
