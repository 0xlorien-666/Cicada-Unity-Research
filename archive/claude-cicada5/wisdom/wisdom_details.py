"""Everything measurable about /tmp/wisdom and /tmp/folly from the 2013 Cicada ISO boot image (BOOT/3301.IMG):
cpio header metadata (mode, owner, mtime, inode, links), hashes, byte statistics, block structure, neighbours in /tmp."""
import gzip, hashlib, collections, math, datetime, sys, numpy as np, zlib
raw=gzip.decompress(open('/home/claude/dl/iso2013/x/BOOT/3301.IMG','rb').read())
i=0; ents=[]
F=['magic','ino','mode','uid','gid','nlink','mtime','filesize','devmajor','devminor','rdevmajor','rdevminor','namesize','check']
while i<len(raw):
    h=raw[i:i+110]
    if h[:6] not in (b'070701',b'070702'): break
    d={F[k+1]:int(h[6+8*k:14+8*k],16) for k in range(13)}; i+=110
    name=raw[i:i+d['namesize']-1].decode(errors='replace'); i=(i+d['namesize']+3)&~3
    data=raw[i:i+d['filesize']]; i=(i+d['filesize']+3)&~3
    if name=='TRAILER!!!': break
    ents.append((name,d,data))
names=[e[0] for e in ents]
for want in ['tmp','tmp/wisdom','tmp/folly','tmp/aberr','usr/local/bin/cicada','usr/local/bin/prime_echo']:
    for n,d,data in ents:
        if n.endswith(want) and n.count('/')==want.count('/') + (1 if n.startswith('./') else 0):
            print(f"{n:28s} ino {d['ino']:6d} mode {oct(d['mode'])} uid {d['uid']} gid {d['gid']} nlink {d['nlink']} size {d['filesize']:6d} mtime {d['mtime']} = {datetime.datetime.utcfromtimestamp(d['mtime'])} UTC  archive-order #{names.index(n)}")
# mtimes of all Cicada-specific files vs stock files
mt=collections.Counter(datetime.datetime.utcfromtimestamp(d['mtime']).date() for n,d,_ in ents)
print('mtime dates across all',len(ents),'entries:',sorted(mt.items())[-8:])
W=[data for n,d,data in ents if n.endswith('tmp/wisdom')][0]; Fo=[data for n,d,data in ents if n.endswith('tmp/folly')][0]
print('\nidentical:',W==Fo,'| size',len(W),'= 8 x',len(W)//8,'| mod 16 =',len(W)%16)
for h in ['md5','sha1','sha256','sha512']: print(f'{h:7s}',hashlib.new(h,W).hexdigest())
c=np.bincount(np.frombuffer(W,np.uint8),minlength=256)
ent=-sum(v/len(W)*math.log2(v/len(W)) for v in c if v)
print('entropy %.4f bits/byte | distinct byte values %d/256 | min count %d max count %d | mean byte %.2f (127.5 random)'%(ent,(c>0).sum(),c.min(),c.max(),np.frombuffer(W,np.uint8).mean()))
chi=((c-len(W)/256)**2/(len(W)/256)).sum(); print('chi2 vs uniform %.1f (df 255)'%chi)
print('printable ASCII share %.3f (random ~0.37)'%(sum(32<=b<127 for b in W)/len(W)))
print('zlib compresses to',len(zlib.compress(W,9)),'bytes (incompressible ~',len(W)+11,')')
for bs in (8,16):
    blocks=[W[k:k+bs] for k in range(0,len(W)-len(W)%bs,bs)]; dup=len(blocks)-len(set(blocks))
    print(f'repeated {bs}-byte blocks (ECB tell): {dup}')
print('bit balance: ones %.4f'%(np.unpackbits(np.frombuffer(W,np.uint8)).mean()))
print('\nfirst 64 bytes:'); 
for k in range(0,64,16): print(f'{k:04x}  '+' '.join(f'{b:02x}' for b in W[k:k+16]))
print('last 32 bytes:')
for k in range(len(W)-32,len(W),16): print(f'{k:04x}  '+' '.join(f'{b:02x}' for b in W[k:k+16]))
open('wisdom_hexdump.txt','w').write('\n'.join(f'{k:04x}  '+' '.join(f'{b:02x}' for b in W[k:k+16])+'  '+''.join(chr(b) if 32<=b<127 else '.' for b in W[k:k+16]) for k in range(0,len(W),16)))
