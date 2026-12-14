"""wisdom == folly (3368 = 8 x 421 bytes, entropy 7.94): planted in Cicada OS /tmp, referenced by no script.
Tests: (1) OpenPGP packet parse; (2) XOR against every offset of every ISO data file + 761.MP3, scoring the first
64 output bytes for printable text and for common file magics; (3) XOR wisdom against itself shifted (repeating-
key structure) - coincidence of bytes at each lag."""
import numpy as np, subprocess, sys
W=np.frombuffer(open('/home/claude/dl/iso2013/initrd/tmp/wisdom','rb').read(),np.uint8)
print(subprocess.run(['gpg','--list-packets','/home/claude/dl/iso2013/initrd/tmp/wisdom'],capture_output=True,text=True).stderr[:300] or "gpg: no output")
MAG={b'\x89PNG':'png',b'\xff\xd8\xff':'jpeg',b'GIF8':'gif',b'PK\x03\x04':'zip',b'\x1f\x8b':'gzip',b'BZh':'bzip2',b'-----BEGIN':'pgp-armor',b'ID3':'mp3',b'%PDF':'pdf',b'\x7fELF':'elf',b'Salted__':'openssl'}
srcs={'_560.00':'/home/claude/dl/iso2013/x/DATA/_560.00','560.17':'/home/claude/dl/iso2013/x/DATA/560.17','761.MP3':'/home/claude/dl/iso2013/x/AUDIO/761.MP3','560.13':'/home/claude/dl/iso2013/x/DATA/560.13'}
pr=np.zeros(256,bool); pr[32:127]=True; pr[[9,10,13]]=True
K=64
for nm,p in srcs.items():
    D=np.fromfile(p,np.uint8); n=len(D)-K; best=(0,0); hits=[]
    for s in range(0,n,4_000_000):
        e=min(n,s+4_000_000); cnt=np.zeros(e-s,np.int16)
        for j in range(K): cnt+=pr[D[s+j:e+j]^W[j]]
        i=int(cnt.argmax())
        if cnt[i]>best[0]: best=(int(cnt[i]),s+i)
        for mg,t in MAG.items():
            m=np.ones(e-s,bool)
            for j,ch in enumerate(mg): m&=(D[s+j:e+j]^W[j])==ch
            for o in np.where(m)[0][:3]: hits.append((t,s+int(o)))
    print(f"XOR with {nm:8s} ({len(D)} bytes): best printable {best[0]}/{K} at offset {best[1]} (random ~{K*98/256:.0f}); magic hits {hits[:5]}",flush=True)
c=[(W[l:]==W[:-l]).mean() for l in range(1,400)]; l=int(np.argmax(c))+1
print("self-coincidence: max %.4f at lag %d (random 1/256=%.4f)"%(max(c),l,1/256))
