# R73 — What survives in the trees?

Reconstruct each 216×216 raster independently from its R72 crop using median interiors of estimated 400/72 grid cells. P32 uses printed darkness. P55 uses R57 binary closing and filling at thresholds 15 and 30. Locate the trunk independently as mean mid-mass axis (mean horizontal coordinate above half row maximum, then average rows 155–180). Translate that axis to column 108. No rotation or size adjustment. Smooth at sigma 2 cells on p32 and 6 on filled p55. Measure angular density maxima and intervening minima on arcs from row 142, angle 0 up and positive clockwise. This is a reconstruction of coarse structure, not recovery of an original asset.

| Radius in cells | p32 gaps (degrees) | p55 gaps (degrees), threshold 15 |
|---|---|---|
|85|−30, 1, 26, 66|−31, 0, 27, 70|
|90|−30, 0, 26, 67|−30, −1, 27, 70|
|95|−28, −1, 25, 67|−28, −2, 26, 70|
|100|−26, −1, 25, 51, 67|−26, −2, 26, 53, 69|

A low right limb, central fork and an additional right-hand gap between radii 95 and 100 are common. The highlighted band was selected after inspection. Across these four arcs 16/17 gaps agree within 3° at either p55 threshold. These are repeated measurements of a few structures, not 17 independent forks. Across all 16 radii 50–125 in steps of five, 32 matches among 53 and 48 gap observations (F1 .634, mirrored .376, best shifted mirror .455). At threshold 30 F1 .574 vs .396. With 7° tolerance the branch density peaks yield .857 vs .556 at threshold 15, .752 vs .541 at 30. The matching direction survives origin and prominence tests. No proof of identical twigs, production order, or intended symbolism.

Run from research with R57/study.py (lowercase r57) and R56 originals. Run [tree.py](r73/tree.py) first to generate the intermediate arrays locally. [Profile](r73/profile.py), [detail](r73/detail.py), [arcs](r73/arc.py), [matches](r73/match.py), [gaps](r73/gaps.py). [Arc output](r73/arc.txt), [peak sensitivity](r73/match.txt), [gap sensitivity](r73/gaps.txt). Score tuples give two observation counts, original F1, reflected F1, then best reflected F1 and shift in degrees.
