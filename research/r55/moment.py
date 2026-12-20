import itertools
GP=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
def f(q):
 p=[GP[j] for j in q]
 return (sum(q),sum(p),sum(i*(i+1)//2 for i in q),sum(i*(i+1)//2 for i in p),sum(i*v for i,v in enumerate(q)),sum(i*v for i,v in enumerate(p)))
A=(26,4,19);B=(22,9,20);E=(18,9,23);C=(8,15,28)
for q in [A,B,E,C]:print(q,f(q))
t=tuple(a+b for a,b in zip(f(A),f(B)));print('doubled midpoint',t)
q=[v for v in itertools.product(range(29),repeat=3) if f(v)[:2]==(50,185)]
print('initial',len(q))
for i in range(2,6):
 q=[v for v in q if 2*f(v)[i]==t[i]];print('through channel',i,len(q),q[:20])
