# Ternary butterfly and order-three invariant — 2026-12-15
Follow-up to research/2026-12-15-ternary-three-channel-control.md. No new verified plaintext. The three-row sum/difference/curvature matrix was already used unnormalized in research/2026-12-14-tensor-anchor-rectangle.md; this pass isolates the cyclic action and its finite-field norm. 
## Algebra
For each fixed nonlocal triple (i,i+243,i+486), i=0..242, rune indices a,b,c in F29, define m=10(a+b+c), v=a-c, w=a-2b+c modulo29. Inverse a=m+15v+5w, b=m-10w, c=m-15v+5w. Exhaustive verification all29^3=24389 inputs. Under readout cyclic rotation (a,b,c)->(b,c,a), m unchanged, v'=-15(v+w), w'=15(3v-w) mod29; verified all24389. Differential action order3, characteristic polynomial x²+x+1, irreducible over F29 since29≡2 mod3, equivalently -3 nonsquare. Quadratic invariant Q=3v²+w² mod29; norm distribution exhaustive over841 differential pairs: zero has1 preimage, every nonzero residue30. Thus Q=0 iff v=w=0 iff a=b=c. Q is a lossy scalar invariant, not a reversible replacement for v,w. Can interpret differential plane over F_(29²) with conjugate third roots, but no source mandates field extension.
## Fixed content controls
Pinned krisyotam/cicada3301 ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d liber-primus/runes-text.txt blob43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Insert empty physical p50, use same eight section-start729 blocks as previous note. For each of m,v,w,Q histogram over243 triples score sum over residues binomial(count,2). Higher concentration only, no fitted parameters. 10000 independent cyclic shifts per block within each page fragment (truncate last before shift), LCG seed3301 multiplier1664525 increment1013904223 mod2^32, continuous state across blocks. Max standardized upper tail over4 using null means and population SD, +1 correction.
pages | observed collisions | null means | family tail
0–2 | 980,968,997,1035 | 1013.331,1014.364,1014.2359,1047.9701 | .98080192
3–7 | 984,981,1015,1076 | 1013.3738,1013.662,1013.9627,1047.294 | .55354465
8–14 | 942,984,1066,1045 | 1014.0166,1012.6083,1013.8807,1047.6537 | .21497850
15–22 | 1027,1028,1048,1040 | 1013.4501,1014.3784,1013.6572,1047.2838 | .44035596
23–26 | 1026,1031,988,1017 | 1013.8184,1012.2479,1013.8541,1047.6022 | .67633237
27–32 | 1049,1043,1037,1029 | 1013.9623,1015.2829,1014.1146,1047.5822 | .43305669
33–39 | 1002,1028,1064,1069 | 1013.8637,1013.1819,1013.7508,1047.8143 | .24037596
40–53 | 1033,1012,1010,1052 | 1013.9481,1012.9703,1014.312,1047.1821 | .68203180
All negative for excess concentration. Opening zero counts m/v/w/Q=10/8/7/0, residue sums3338/3467/3455/3695, descriptive only. Norm baseline differs from other channels and has own null. No independently marked triplet direction/destination; no plaintext. 
## Next
The quadratic norm is an order-three orientation-independent checksum; distinguish it from the two independent differential coefficients. Require independently justified predicted constraints or known-solution calibration before further transfer. Do not claim field extension or composition as evidence of manuscript design.