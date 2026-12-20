import re,sys,hashlib
import numpy as np
from pathlib import Path
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
S=[np.array([[int(v) for v in l.split()] for l in p.strip().splitlines()]) for p in re.split(r'\r?\n\s*\r?\n',b.decode().strip())]
for name,a in zip(('Instruction','Audio','Wisdom'),S):
 d=np.diff(np.diff(a,axis=0),axis=1)
 print(name)
 for n in (72,280,409):
  print(n,'raw',(np.argwhere(a==n)+1).tolist(),'mixed',(np.argwhere(d==n)+1).tolist())
  if n==409:
   for i,j in np.argwhere(d==n):print('409 source plaquette',(i+1,j+1),a[i:i+2,j:j+2].tolist())
