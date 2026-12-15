# Dagaz: six diagonal planes in opening cube
2026-12-15. R17/R18/R24. No verified new plaintext. Follow-up to research/2026-12-15-dagaz-diagonal-register.md and research/2026-12-14-sigel-cube-axis-control.md. Prior cross_plane_transfer concerned different central planes; no rerun.
## Fixed transfer test
Pinned krisyotam/cicada3301 ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d liber-primus/runes-text.txt blob43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Concatenate physical p0–2 lengths262,266,201; GP indices zero-based. Centered coords x,y,z=-4..4, i=(x+4)+9(y+4)+81(z+4). For each (i,j,k) in (x,y,z),(x,z,y),(y,z,x), s in +1,-1, plane coords i=u,j=s*u,k=v for u,v=-4..4. Take diagonal union abs(u)=abs(v) (17 positions) as in p33 fixed diagonal test; compare prior exact pair index243,GP869 with no fitted orientations/values. Six distinct masks. 
|Plane|Full plane index/GP|Diagonal union index/GP|
|---|---|---|
|x=y|1135/4166|237/876|
|x=-y|1174/4291|252/929|
|x=z|1135/4163|231/863|
|x=-z|1132/4118|258/942|
|y=z|1077/3904|246/889|
|y=-z|1106/4008|243/916|
No exact joint transfer, one index-only match. 20000 independent within-physical-page shuffles (LCG seed3301, state=(1664525*state+1013904223) mod2^32, Fisher-Yates j=floor(state/2^32*(i+1))). Number of draws with any of six masks matching index243=1245, GP869=364, both simultaneously=29. Conditional frequency of an index-only-or-both match .06225; NOT a global discovery p-value or positive result. No re-selection.
## Geometry, independent of rune values
Plane incidence multiplicities for 729 positions: 0 planes336, 1 plane336, 2 planes24, 3 planes32, 6 planes1; all other multiplicities0. Union393, complement336. The 2-plane points are noncentral axis points (three axes each eight), 3-plane points noncentral body diagonal points (four diagonals each eight), common centre one. Thus 336+336+57=729. Six plane diagonal masks collectively reduce to four body diagonals (33 distinct cells) with index sum468 and GP1726; plane union index5432 GP19783. The repeated dimensions33,57,336 are consequences of the constructed 9³ geometry, not evidence that page33 or p57 is an address. Note 336 outside planes are positions with three distinct absolute coordinates; union intersections have repeated absolute coordinates in at least two pairs or zeros. Under full signed permutation group48, outside consists of four orbits size48 and six size24 (three distinct nonzero magnitudes or zero plus two distinct nonzero magnitudes). No numerical content test based on these newly observed geometry counts.
## Next
If artwork defines a three-channel separation, evaluate the fixed geometric partition (outside / one plane / intersection) on independent material; avoid choosing based on these counts. Need independent operand, source coordinate mapping and validation. No new plaintext.