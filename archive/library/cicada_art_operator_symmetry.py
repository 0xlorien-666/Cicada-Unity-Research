import sympy as s
from pathlib import Path
# Original data and basis definition from our prior script, without running its searches.
source=Path(__file__).with_name('cicada_tensor_blocks.py').read_text()
exec(source.split('D={}')[0])
p=29
for name,M in [('Wisdom',A),('Instruction',B),('Audio',C)]:
 n=M.rows; J=s.eye(n)[:,::-1]; k=n//2
 X,S,T=blocks(M)
 print(name)
 def canonical(M):
  v=[int(x)%p for x in M]; c=pow(next(x for x in v if x),-1,p); return tuple(x*c%p for x in v)
 results=[]
 for label,N in [('I',M),('H',M*J),('V',J*M),('R180',J*M*J),('transpose',M.T),('R90',M.T*J),('R270',J*M.T),('anti-transpose',J*M.T*J)]:
  Y,U,W=blocks(N)
  assert U==S or U==blocks(M.T)[1]
  print(label,'even',list(U),'odd',list(W))
  results.append((tuple(U),tuple(W),canonical(U),canonical(W)))
 print('distinct full arrays',len({tuple(N) for N in [M,M*J,M.T,M.T*J]}),'distinct block pairs',len({r[:2] for r in results}),'distinct projective block pairs',len({r[2:] for r in results}))
 assert blocks(M*J)[1:]==(S,-T)
 # On combined space even+odd, sign matters if both channels present.
 print('H action on even/odd combined coordinates is diag(+I,-I)')
 print('transpose metric even',s.eye(k)+2*s.ones(k,k),'odd',s.eye(k))
 G=s.eye(k)+2*s.ones(k,k)
 assert blocks(M.T)[1]==G.inv()*S.T*G and blocks(M.T)[2]==T.T
 print()
