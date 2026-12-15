# Ternary parity held-out and adjacency control — 2026-12-15
Follow-up to research/2026-12-15-ternary-shell-parity.md. No verified new plaintext.
## Frozen rule and source
Pinned krisyotam/cicada3301 ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d liber-primus/runes-text.txt blob43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7, insert empty physical p50. Section boundaries from Leo-Y-Zhang/LiberPrimusAnalysis pinned 0b907164e95e3a44ee74c1d28efbf4688b770865 build_dataset.py SPEC. Use first729 rune indices of every section with >=729, no moving-window selection; p54–55 length308 excluded. Opening p0–2 is discovery, others nonoverlapping transfer blocks for this frozen rule, not globally untouched corpus.
## Critical simplification
For unsigned ternary digits d_j in {0,1,2}, number of nonzero balanced digits modulo2 = sum(1-d_j) mod2 = sum(d_j) mod2 = linear index mod2, because six is even and 3^j odd. Thus even/odd tensor shells are simply even/odd linear addresses, excluding centre364 from even. Ascending-address matching gives 364 adjacent pairs: (0,1),(2,3),...,(362,363), then (366,365),(368,367),...,(728,727). All distance1. No special tensor-dependent pairing. Low equal-rune count is ordinary adjacent-doublet suppression. Across 8 blocks 21/2912 paired equal, 45/5824 adjacent equal, 198/5816 distance2 equal. Expected paired count using all adjacent rate=22.5. Previous unrestricted shuffles destroy adjacency, making the prior low-equality tail misleading as evidence of geometric structure.
## Transfer and stronger null
Signed differences even−odd in rune indices and GP values, equality counts:
pages | index | GP | eq | all adjacent eq | lag2 eq
0–2 | -6 | -2 | 2 | 4 | 16
3–7 | 11 | 8 | 3 | 5 | 32
8–14 | -199 | -949 | 2 | 7 | 22
15–22 | 111 | 419 | 1 | 1 | 22
23–26 | -257 | -1042 | 5 | 9 | 25
27–32 | 209 | 992 | 3 | 9 | 32
33–39 | -345 | -1436 | 2 | 7 | 23
40–53 | 8 | 112 | 3 | 3 | 26
111/419/308 recurrence (earlier seven-rune window totals) is retrospective, not a successful predicted transfer.
Use independent cyclic shifts of each original physical page fragment within each first729 block (last fragment truncated before shuffling), preserving inventory and nearly all adjacency. 20000 draws per block; LCG seed3301, multiplier1664525 increment1013904223 mod2^32, continuous state across blocks, offset floor(state/2^32*length). Count joint absolute differences <= observed, also fixed opening thresholds <=6 and <=2, and equality <= observed. Raw counts out of20000:
0–2 33,33,14696
3–7 88,11,18241
8–14 11780,8,3899
15–22 5575,5,19277
23–26 16628,4,17094
27–32 10144,0,10224
33–39 16301,18,5007
40–53 340,7,19721
Opening joint closeness33/20000 remains uncommon in this conditional null but is exploratory/post hoc and no global multiplicity correction. Opening equality2 has lower tail14696/20000, not unusual. None of seven transfer blocks meets both opening thresholds. Own-block thresholds descriptive, not frozen prediction. Page rotations not a complete cipher-aware null.
## Conclusion
Parity readout reduces to alternating sums around centre, not evidence specific to 3^6 geometry. No replicated opening-scale balance; adjacent suppression replicates but is explained by linear pairing. Do not use the earlier equality deficit as evidence for tensor complementarity. Prior signed-permutation geometry remains correct. Seek independently defined nonadjacent tensor relation with a local-order-preserving null.