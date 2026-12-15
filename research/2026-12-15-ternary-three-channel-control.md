# Three-channel ternary digit-sum control — 2026-12-15
Follow-up to research/2026-12-15-ternary-parity-heldout-adjacency-control.md. No verified new plaintext. Source: krisyotam/cicada3301 pinned ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d liber-primus/runes-text.txt blob43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Insert empty physical p50. Existing section boundaries from Leo-Y-Zhang/LiberPrimusAnalysis build_dataset.py SPEC, previously pinned 0b907164e95e3a44ee74c1d28efbf4688b770865. First729 per section with >=729, same as parity transfer; no window selection.
## Geometry
For unsigned base3 digits d_0..d_5 of zero-based stream address i, balanced digits b_j=d_j-1. Class C=sum(b_j) mod3=sum(d_j) mod3 (six offset divisible by3). Three classes243 each, each intersects i mod3 residue in exactly81. This is not linear address residue mod3, though each consecutive triple [3j,3j+1,3j+2] has exactly one member of each class; rank pairing the three lists merely pairs adjacent triples, so do not use that as independent geometry evidence. Instead cycle most significant digit d_5->(d_5+1) mod3, equivalently i->(i+243) mod729. This has order3, 243 disjoint triples, no fixed positions, and advances channel C->C+1. This is an affine ternary shift, not Dagaz/Sigel signed permutation (which preserves the origin). A channel partition can be viewed as a codimension-one kernel and its two cosets over F3; no source proves choice of kernel/shift.
## Opening actual values
C0 length243 index3302 GP11914 F11; C1 length243 index3547 GP13001 F8; C2 length243 index3252 GP11866 F15. Index3302 proximity to3301 is post hoc. No close three-way balance. Distinguish this partition from contiguous243 blocks already tested in archive/library/cross_gap_audit_results.txt.
## Fixed content tests
Measures: range of 3 index sums, range of 3 GP sums (both lower better), number of 243 nonlocal triples (i,i+243,i+486) whose rune indices sum to0 mod29, total equality count across all 3 unordered pairs per triple (both upper better). Use 20000 within-physical-page fragment independent cyclic shifts per block (last page truncated to first729 boundary before shift), preserving inventories and most local adjacency. LCG seed3301 multiplier1664525 increment1013904223 mod2^32, continuous state across blocks, offset floor(state/2^32*fragment length). Max directional standardized score over4 with null mean and population SD, +1 correction. Results:
pages | observed [index range,GP range,zero triples,equal pairs] | null means | family tail
0–2 | [295,1135,10,22] | [214.27665,877.0242,8.4222,24.95695] | .6918154
3–7 | [156,552,9,25] | [223.40195,927.1262,8.31785,25.25175] | .5327234
8–14 | [196,749,6,20] | [234.77905,971.01925,8.37585,25.22365] | .7163142
15–22 | [260,949,9,24] | [253.07825,1037.5873,8.3814,25.8238] | .8408580
23–26 | [186,765,10,21] | [252.73605,1033.3866,8.3621,25.33625] | .6663167
27–32 | [258,1105,4,19] | [227.0196,944.02125,8.39815,24.8984] | .9466027
33–39 | [371,1612,11,17] | [228.1829,935.05965,8.40405,24.90725] | .4931753
40–53 | [187,853,11,30] | [240.25825,977.0685,8.38985,24.9361] | .4076796
All negative; no correction across sections needed to reject evidence claim because none individually convincing. Not a globally untouched corpus, not a general rejection of ternary shifts. No fitted key, no new plaintext.
## Next
If there is an independently marked order-three instruction, use the fixed affine translation and signed ternary coordinate changes to form a candidate operator language. Without source-defined direction/destination, avoid proliferating arbitrary kernels or mixing operators. A reversible three-point transform on each triple can separate sum and two contrasts; it is algebraically valid, not an authenticated cipher.