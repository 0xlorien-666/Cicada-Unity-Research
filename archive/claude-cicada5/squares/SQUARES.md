# Independent check of the "folding / finite geometry" post (13 Dec 2026)
Data: scream314/cicada3301 assets/2014/stage07/magicsquares.txt (fetched, copy here).
Scripts: verify_squares.py, blocks.py, combos.py. Arithmetic mod 29 throughout.

## The squares (documented)
A 5x5 centre 809, magic sum 3301 · B 7x7 centre 331, sum 1033 · C 5x5 centre 91, sum 1033.
All rows, columns and both diagonals hit the sum; all three are 180°-symmetric (not mirror- or transpose-symmetric).

## Claims 1–3 (fold reconstruction, 34 = 17 + 17) — TRUE, but structural
- 5x5: 13 independent cells under 180° symmetry; the 3x3 quadrant fixes 9; the 12 magic lines fix the other 4
  (rank 4) → full reconstruction. ✔
- 7x7: 25 independent cells; 4x4 quadrant fixes 16; magic lines have rank 6 on the 9 unknowns → 3 free parameters. ✔
- Quadrant cells on the original square's outer edge: 5 + 7 + 5 = 17; inside: 4 + 9 + 4 = 17. ✔
Caveat: all of this holds for EVERY 180°-symmetric magic square of those sizes. It says nothing about Cicada's numbers.

## Claim 4–6 (components, periods 28 and 14, AGL(1,29) of order 812) — PARTLY reproduced
Natural split: a 180°-symmetric M commutes with the flip, so it splits into a mirror-even block and a
mirror-odd block (5x5 → 3x3 + 2x2; 7x7 → 4x4 + 3x3).
- A's odd 2x2 block mod 29 has (linear) order **28**; C's odd 2x2 block has order **14**. ✔ (likely the post's numbers)
- But in this construction they do NOT share a fixed point on the projective line (A fixes (1,2),(1,12); C fixes
  (1,0),(1,11)), and together they generate a group of order 28, not 812. ✘ as stated — needs the exact recipe.
- Controls: a menu of 9 simple combinations (X, Y, X±Y, XY, YX, X·Y⁻¹ …) of the blocks contains both orders 28 and 14
  for 88/150 random 180°-symmetric magic-square pairs. Orders 28/14 are common in PGL(2,29) (≈21 % / 11 % of elements).

## Claims 7–8 (Singer cycle of 871 points, 30-marker difference set, flat Fourier √29) — generic
- B's natural odd 3x3 block has projective order 280, not 871. ✘ in this construction.
- One ad-hoc variant (B's leading even 3x3) IS a Singer cycle (order 871) — showing how easy they are to hit.
- A random invertible 3x3 matrix mod 29 is a Singer cycle ≈30 % of the time (theory 792/2613 = 30.3 %;
  control: 92/300 random squares' odd blocks). The same 9-item menu yields a Singer cycle for 134/150 random squares.
- Every Singer cycle on PG(2,29) gives a perfect (871, 30, 1) difference set, and every perfect difference set has
  all nonzero Fourier magnitudes exactly √29. These are theorems, so they add no evidence beyond "a Singer cycle exists".

## Verdict
Arithmetic on the squares: correct. Fold reconstruction and 17/17: correct but true of any such square.
28/14: reproduced as orders of the odd blocks. Shared fixed point / 812 / 871: not reproduced without the exact
construction, and controls show these outcomes are common for random squares. No evidence yet that Cicada
intended a machine here; the post's own caveat is accurate and should be kept prominent.
