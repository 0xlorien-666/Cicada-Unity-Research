# Restart audit / R24 positional checksum calibration — 2026-12-14 UTC
No new verified LP2 plaintext. R24/R03/R17/R18. Source: krisyotam/cicada3301 at ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d, liber-primus/runes-text.txt blob 43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Use physical p50 empty, following segments shifted +1. Fixed C=A22∘A16 from prior R24; 1-based addresses GP−1, zero-based rune indices. No new target searched.
## Audit
Recovered Library Unity_Original_Research_Recovery.zip (1791114 bytes); ZIP SHA256 0588015cd6eb01fe632e9db128a516901ab3d66cb4049a6dd6efeac1c569fe7e; ZIP integrity test passed, all 123 listed members independently matched length, raw SHA256 and SHA256 Git blob ID (hash of blob header + bytes). 199 manifest exclusions remain. This verifies recoverability, not live Git tree inclusion. No authenticated tree enumeration/clone; eight standalone large files and raw binaries not recovered in this pass; R03 original ordered ledger missing. Prior 628 count is snapshot, not live total. Owner listing in restart test showed same 10 repos. No upstream writes.
## Fixed calibration
Physical p56 decrypt by subtracting successive primes−1 mod29, fourth F passed through without advancing clock; title AN END matches. p57 identity. Fixed nonoverlapping length7 blocks from beginning, discard tail. For each input block w, construct y=C(w), enumerate Cartesian product of fibers C^-1(y_j), compare input-derived exact sum indices I and GP prime sum P. This is synthetic application to solved material, not actual manuscript mechanism. Checksums are oracle-provided; no independent artifact supplies them. Additional p56 ciphertext control. Number of uniquely recovered blocks:
| input | blocks | lookup alone | I | P | I+P | max surviving I+P | swap ambiguity blocks |
|---|---:|---:|---:|---:|---:|---:|---:|
| p56 plaintext |12|0|0|4|6|3|6|
| p57 plaintext |13|0|1|5|6|9|7|
| p56 ciphertext |12|0|1|1|3|6|9|
All ambiguous blocks contain distinct input symbols sharing a lookup output; exchanging their positions preserves both sums. Therefore no number of permutation-invariant symbol sums can distinguish that swap.
## Follow-up, fixed after initial results
Test W=sum((j+1)*w_j) mod29 as illustrative order-sensitive oracle. All 25/25 plaintext and 12/12 ciphertext blocks unique after I+P+W. This is exploratory on same blocks; no untouched holdout, no significance claim and no evidence this checksum is encoded in artwork. Single swap changes W by (j-k)*(w_k-w_j) mod29, nonzero for distinct positions within length7 and distinct indices. Multiple swaps can cancel; not a general inversion theorem. Next independently derive an actual ordered side-channel from source physical geometry before testing new unsolved material. Do not use target-derived W to claim decryption.
## Reproduction (Python, original runes-text.txt as argument)
```python
from itertools import product
from pathlib import Path
from collections import defaultdict
import sys
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
s=[[A.index(c) for c in z if c in A] for z in Path(sys.argv[1]).read_text().split("%")]
assert len(s)==57
p=s[:50]+[[]]+s[50:]
assert (len(p[16]),len(p[22]),len(p[56]),len(p[57]))==(267,131,85,95)
C=[p[22][P[p[16][q-2]]-2] for q in P]
f=defaultdict(list)
for i,y in enumerate(C): f[y].append(i)
pr=[]
for q in range(2,1000):
    if all(q%r for r in pr): pr.append(q)
k=occ=0
plain=[]
for c in p[56]:
    if c==0: occ+=1
    if c==0 and occ==4: plain.append(c); continue
    plain.append((c-pr[k]+1)%29); k+=1
def checks(w): return sum(w),sum(P[i] for i in w),sum((j+1)*i for j,i in enumerate(w))%29
for name,x in [("p56 plain",plain),("p57 plain",p[57]),("p56 cipher",p[56])]:
    rows=[]
    for start in range(0,len(x)-6,7):
        w=x[start:start+7]; a,b,c=checks(w)
        n=[0]*5
        for v in product(*(f[C[i]] for i in w)):
            u,t,h=checks(v)
            n[0]+=1; n[1]+=u==a; n[2]+=t==b; n[3]+=(u,t)==(a,b); n[4]+=(u,t,h)==(a,b,c)
        rows.append(n)
    print(name,len(rows),[sum(r[j]==1 for r in rows) for j in range(5)],rows)
```
Fresh enumeration performed in JavaScript against pinned source; Python above is equivalent reproduction, not separately executed here.
