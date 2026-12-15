"""Unpack BOOT/3301.IMG (gzip'd cpio 'newc' initramfs of Cicada OS, Tiny Core based) and list files that are not
stock Tiny Core: look for anything about primes, wisdom, folly, 3301, 1033."""
import gzip, os, sys
raw=open(sys.argv[1],'rb').read()
try: raw=gzip.decompress(raw)
except Exception as e: print("not gzip:",e)
out=sys.argv[2]; i=0; files=[]
while i<len(raw):
    if raw[i:i+6] not in (b'070701',b'070702'): break
    h=raw[i:i+110]; f=lambda k:int(h[6+8*k:14+8*k],16)
    mode,fsize,nsize=f(1),f(6),f(11); i+=110
    name=raw[i:i+nsize-1].decode(errors='replace'); i=(i+nsize+3)&~3
    data=raw[i:i+fsize]; i=(i+fsize+3)&~3
    if name=='TRAILER!!!': break
    files.append((name,mode,len(data)))
    p=os.path.join(out,name)
    if (mode&0o170000)==0o100000:
        os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'wb').write(data)
print("files:",len(files))
