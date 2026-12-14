"""Check every arithmetic claim in Cicada_ELIAPE.pdf (6 Dec 2026)."""
import sys; sys.path.insert(0,'..'); from gp import PRIMES
sq1=[[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]]
sq2=[[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]]
def chk(s,name):
    rows=[sum(r) for r in s]; cols=[sum(c) for c in zip(*s)]
    d1=sum(s[i][i] for i in range(5)); d2=sum(s[i][4-i] for i in range(5))
    print(name,"rows",rows,"cols",cols,"diags",d1,d2)
chk(sq1,"page5 "); chk(sq2,"page16")
isp=lambda n:n>1 and all(n%d for d in range(2,int(n**.5)+1))
print("341^312 =",341^312,"| 341-312 =",341-312,"| 91 =",91==7*13,"| 809 prime:",isp(809),"| 91+809 =",91+809)
print("3301 prime",isp(3301),"1033 prime",isp(1033))
for b in (110,):
    paired=[p for p in PRIMES if (b-p) in PRIMES]; print(f"reflect around {b//2}: paired {len(paired)} {paired}, unpaired {29-len(paired)}")
print("pair counts for every boundary b (b-p):",{b:sum((b-p) in PRIMES for p in PRIMES) for b in range(60,220,2) if sum((b-p) in PRIMES for p in PRIMES)>=12})
