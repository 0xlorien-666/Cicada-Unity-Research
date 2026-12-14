"""List and extract the 2013 Cicada OS ISO (MD5 74062dee4093c6ca0340cda23f0e994b, from connortumbleson.com, the
archive referenced by iBotPeaches/cicada_3301). Pure-python ISO9660 reader (pycdlib)."""
import pycdlib, os, sys
iso=pycdlib.PyCdlib(); iso.open(sys.argv[1]); out=sys.argv[2]
for root,dirs,files in iso.walk(iso_path='/'):
    for f in files:
        p=(root.rstrip('/')+'/'+f); dst=os.path.join(out,p.strip('/').replace(';1',''))
        os.makedirs(os.path.dirname(dst),exist_ok=True); iso.get_file_from_iso(dst,iso_path=p)
        print(f"{os.path.getsize(dst):>10d}  {p}")
