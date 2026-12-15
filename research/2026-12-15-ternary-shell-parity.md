# Ternary invariant shells and parity balance — 2026-12-15
Follow-up to research/2026-12-15-dagaz-sigel-composition.md. No verified new plaintext. Pinned krisyotam/cicada3301 ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d liber-primus/runes-text.txt blob43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Opening physical p0–2 lengths262,266,201, concatenate zero-based GP indices. Address i=364+3a+b+27c+9d+243e+81f with balanced ternary digits −1,0,+1. Weight k=#nonzero digits invariant under signed digit permutations.
## Shell data
k, size, index sum, GP sum, F count:
0,1,21,79,0
1,12,154,546,0
2,60,815,2959,1
3,160,2310,8494,8
4,240,3404,12459,13
5,192,2579,9312,10
6,64,818,2932,2
Generating polynomial (1+2t)^6. At t=1 total729; t=−1 difference even−odd=1; exclude centre (Ingwaz) yields364 each. Both channels invariant under signed digit permutations; each divides into182 antipodal pairs. Even noncenter index5037 GP18350 F16; odd index5043 GP18352 F18. Difference6 indices,2 GP,2 F. Geometric parity balance holds in every even-dimensional ternary tensor; for odd dimension odd exceeds even by1. This is not the prior 336/336/57 partition.
## Numerical controls
First batch 20000 independent within-page Fisher-Yates shuffles, LCG seed3301 multiplier1664525 increment1013904223 modulo2^32, j=floor(state/2^32*(i+1)). Shell ANOVA between-weight sums of squares excluding centre (weighted by shell size, overall mean of noncenter positions) for index and GP respectively205.1536058 and4103.048947; null means356.1007123 and5970.7259042; upper tails .7172641 and .6330183. No excess between-shell separation.
Pair ascending original addresses in even and odd noncenter channels; fixed rank pairing is constructed, not source-specified. Equality2/364, modular negation6/364, Atbash15/364, null means12.64545,12.6787,12.81445. Upper-tail tests for excess matches negative.
Second descriptive batch50000 with same algorithm and seed restarted (overlaps first batch, not independent replication). Metrics [absolute index-total difference,absolute GP-total difference,rank equality,rank negation,rank Atbash] observed[6,2,2,6,15], null means[182.1386,744.89434,12.64138,12.67988,12.78416]; lower-tail raw counts[1218,145,16,1501,39325] and +1 tails [.0243795,.00291994,.000339993,.0300394,.7865043]. Joint closeness index<=6 AND GP<=2 occurred44/50000 (plus-one .000899982). Two sums correlated. Max absolute standardized deviation across five metrics, using null means and population SD from same controls, tail .01729965; this is conditional on current five-metric family, NOT global significance. Lower-tail and joint-closeness observations selected after inspecting values and many prior exploratory geometries. Not independent predictions, not evidence of a deciphered message. Equality deficit is potentially worth following only with frozen independent test and justified pairing. No retuning.
## Next
Freeze parity split and ascending-address pairing for a genuinely independent 729-position block, if one can be justified by original section structure. Do not select windows to reproduce near-balance. Need source-defined independent choice of layout and relation. No source-defined mapping of seven weight shells to p33's seven planar rings or prime ladder; their sizes differ, so no direct bijection implied. Preserve separate geometric vs numerical facts.
