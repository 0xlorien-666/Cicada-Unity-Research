# R34 · Position-sensitive check for the four R03 prefixes

2026-12-18 · Exploratory reconstruction. No verified plaintext. Read [R33](2026-12-18-nine-word-square.md) and the [earlier positional checksum calibration](2026-12-14-restart-r24-position-checksum.md). R03 remains blocked on the original constraint ledger.

## What can be reconstructed

Use LP2 pages 0–2 in reading order. Groups 84–92 include the heading in the group count. Arrange these words left to right in three rows. Hide group 87, the seven runes at positions 377–383 (one-based). F is index 0, consumes a position and is never skipped. Punctuation has no weight. The word-sum rows in zero-based indices are (87,91,84), (x,83,72), (39,153,5).

1. R33's determinant test gives 12397x − 938667 ≡ 0 modulo 729. The only x from 0 to 196 is 111.
2. The cofactor in row 3, column 1 is C31 = 91×72 − 84×83 = −420. It excludes the hidden cell. The **fitted** convention −C31 − 1 gives GP total 419. Neither this sign nor the unit subtraction came from an independent instruction.
3. Represent each word by a polynomial whose coefficients are its rune indices from first to last, starting with the constant term. At t=1 its value is the index sum. Its derivative is the weighted sum with weights 0,1,2,… within that word. Write D(t) for the determinant of the nine polynomials. The derivative D′(1) is the sum of each weighted value times its cofactor. The script independently checks the expansion by convolution.
4. The weighted rows are (276,238,165), (m,229,126), (59,855,2). With x=111, D′(1) = 583587 + 12397m. Impose the **retrospective** match D′(1) ≡ C31 modulo 729. Then 387 + 4m ≡ 309, uniquely giving m=345 within 0–588. The observed D′(1) is 4860552. Switching all weights to 1,2,3,… adds 3D(1) to this derivative, leaving its residue unchanged.

The sign convention and residue match were found with the original visible. Masking after discovery prevents direct reuse of the hidden values in the calculation. It cannot undo the selection of this rule. Earlier exploration included GP weights, first and absolute differences, weighted determinants, and residues modulo 29 and 729. No exhaustive trial count exists for that exploration.

## What the four-candidate result requires

All four alternatives assume the existing R03 exact prefix constraints, hence the known suffix OE TH R NG AE. All four have index total 111 and prime total 419. No English crib is used.

| Prefix | Weighted sum | D′(1) mod 729 |
|---|---:|---:|
| J Y |347|317|
| P A |345|309|
| A P |334|265|
| Y J |332|257|

Only P A passes. This selects the original ciphertext order among four. The prime convention also selects the original column order among R33's six permutations, since swapping the last two columns reverses the sign. The derivative congruence alone survives that swap.

## Controls and failure to transfer

- Among 29^7 ordered strings, the two totals leave 7,387,590 and adding m=345 leaves 49,765. Even the known multiset leaves 38 of 5040 permutations. Supplying a fourth quantity, the actual GP moment 1323, would still leave 1530 unrestricted strings. This last value is an oracle, not a prediction.
- Across 2853 overlapping nine-word windows in source sections 007–017, six pass determinant divisibility, one passes the prime convention and three pass the derivative test. Only the discovery window passes all three. None of the five other determinant hits passes either extra condition. These are previously explored data, not a blind validation set.
- Shuffle each word internally, preserving each cell's rune multiset, totals, cofactors and determinant. With NumPy seed 3301, 153 of 100000 trials match C31, 1254 match any cofactor and 2477 match either sign of any cofactor. These conditional frequencies omit earlier model selection and do not establish intent.
- This arithmetic supplies no decryption key for R31. Reopen R17/R18 with an independently selected window, orientation, modulus and sign rule, then predict an unseen word before reading it.

## Reproduce

Run [r34_cofactor.py](r34_cofactor.py) with Python 3.10+ and NumPy 2.3.5, passing a local [cicada_tools checkout at 717625c](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71) as its sole argument. The script validates the same canonical JSON digest as R32 and R33. It reads no upstream executable code.
