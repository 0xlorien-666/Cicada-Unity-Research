# Checking "Liber Primus Explained Like an Ape" (6 Dec 2026)

Inputs: `Cicada_ELIAPE.pdf` and `cicada_tools-main.zip`. The zip is the public cicada_tools repo; its numbered LP2 page transcriptions were used here. Scripts are in this folder.

## 1. Arithmetic claims (`verify_claims.py`): all correct
- Page 5 square: every row, column and diagonal sums to 1033. Page 16 square: every line sums to 3301. Both checked.
- 341 XOR 312 = 109. 341 − 312 = 29. 91 = 7×13. 809 is prime. 91 + 809 = 900.
- Reflecting the Gematria primes around 55 (pairing p with 110−p) gives 12 paired and 17 unpaired. The PDF's own caveat holds: other boundaries pair 14, 16, 18, 20 or 22 primes (for example 114 gives 20 and 120 gives 22). So 110 doesn't stand out.

## 2. Look-elsewhere check on 109/29 (`lookelsewhere.py`)
I tested all 25 matching cell pairs from the two squares, using XOR, difference and sum, and looked for a Gematria prime, 29, 1033 or 3301. Only the 341/312 pair hits, and it shows up twice because the squares are symmetric.
- **Plausible but unproven:** it's a real and fairly unusual coincidence. Still, 75 tests against about 31 target numbers will turn up one hit fairly often.

## 3. Folding test (`fold_test.py`): no signal
- **Hypothesis:** the 56 unsolved pages fall into 14 Klein four-groups {i, 55−i, i+28, 27−i}, and the first one is {0, 27, 28, 55}, which matches the PDF exactly. Stacking or folding a group's pages should reveal plaintext.
- **Method:** I treated each page as a grid of transcribed lines. Each page could be flipped horizontally, vertically or both. I combined overlapping cells as signed sums mod 29 across all orientation and sign choices, then took the highest index of coincidence.
- **What English would score:** solved English in rune space has IoC 1.88. Random text scores 1.0.

| | best IoC |
|---|---|
| 14 Klein groups: mean / max | 1.141 / 1.525 |
| 300 random 4-page groups: mean / 95th percentile / max | 1.123 / 1.485 / 1.619 |
| Page pairs inside groups: max | 1.265 |
| 1,000 random pairs: 95th percentile / max | 1.173 / 1.514 |

- **Documented:** the Klein groups score the same as random groupings. The higher values only appear where the overlap is small (about 64 cells), and that's ordinary small-sample noise. None of it comes close to English.
- **Caveat:** this tests overlay by transcribed line and column. It doesn't test alignment on artwork landmarks, physical folds that don't follow the text grid, or any rule that selects pages without combining them.

## Verdict
The numbers in the PDF are correct, and the PDF is honest when it says "not a claimed solution." The fold-and-overlay version of the idea, tested as written, gives nothing beyond chance.
