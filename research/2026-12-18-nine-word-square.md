# R33 · Nine-word square · 2026-12-18

**Exploratory.** This is a reconstruction using [R32](2026-12-18-boundary-377.md), not an authenticated magic square like those in R15. R03 remains blocked. No plaintext recovered.

Use one-based positions and groups, including the heading, over LP2 pages 0–2. Join across printed lines and page edges. Count all runes, F included, with no interrupts. Fill rows left to right from groups 84–92. For each word take the sum of zero-based indices or of GP prime values separately.

| Groups | Index row | Sum | GP row | Sum |
|---|---|---:|---|---:|
|84–86|87, 91, 84|262|323, 334, 316|973|
|87–89|111, 83, 72|266|419, 294, 257|970|
|90–92|39, 153, 5|197|139, 569, 12|720|

Index columns sum to 237, 327, 161. The diagonals total 175 and 206. No equal magic lines or half-turn invariance. Horizontal index differences are (4,−7), (−28,−11), (114,−148). Vertical differences are (24,−8,−12), (−72,70,−67). See the script for prime-value and adjusted differences. All eight square symmetries preserve absolute determinant by algebra. These are not eight confirmations.

## An exact arithmetic check for R03

The index determinant is 437400 = 600 × 729. The GP determinant is 26582635, residue 379 modulo 729. The unadjusted index total is 725. Replacing 39 by 43 to emulate the four dots gives total 729 but determinant 435720, residue 507. No single +4 placement anywhere, or nonnegative distribution of four units among the three bottom cells, makes the determinant divisible by 729. A separate punctuation total remains possible.

Hide the left middle entry at 377–383. Write x for its index sum. The determinant is 12397x − 938667. Modulo 729 this becomes 4x + 285. The coefficient comes from 84 × 153 − 91 × 5 = 12397 = 17 × 729 + 4. The only solution of 4x + 285 = 0 modulo 729 in 0–196 is 111. No page 1 subtotal is required for this calculation. It was selected with the complete data visible, so it is a retrospective check. R32 already gives 266 − 83 − 72 = 111. All four R03 alternatives J Y, P A, A P and Y J followed by OE TH R NG AE give 111 and GP 419. A sum alone cannot determine their order.

## Controls and transfer

- Exact integer enumeration gives 1872 of 362880 permutations with determinant divisible by 729. Of 216 arrangements keeping the three ordered row totals, six qualify. They are precisely the simultaneous permutations of columns. Neither left-to-right orientation nor a key follows. These counts depend on the selected nine values.
- Across 2853 overlapping nine-word windows within source sections 007–017, six have determinant divisible by 729. Group 84 is the only one among the opening 150 windows. The others start at section-local one-based groups 008/29, 011/13, 014/457, 014/471 and 014/584.
- For every other contiguous three-page span inside sections 008–014 with nonempty pages, replace 729 by the span's total rune count. Drop potentially clipped first and last words. Test raw determinant divisibility and R32 row totals with four added for a period before the first word of a row. Across 34 spans and 5455 overlapping placements, eight determinants qualify. None also matched even one corresponding adjusted page length. None of the 5455 matched two adjusted rows.
- In a separate local test on physical pages 3–55, drop edge words and compare each marked three-word sum with its page length. Of 147 starts immediately after a transcription period, one matched raw, none with +4, two with +5. Other offsets 1–3 gave zero. Periods are proxies. Individual marks were not all inspected. This is sparse evidence and no new rule is claimed.

## Reproduction and scope

Run [r33_square.py](r33_square.py) with Python 3.10+ and NumPy (tested with 2.3.5), giving a local [cicada_tools checkout at 717625c](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71) as the sole argument. R32 canonical JSON digest enforced. All tests are deterministic. The masked calculation and exact column-orbit assertion are arithmetic checks, not blind positive controls. Prior selection included the word window, grouping, modulus and determinant. No intent probability follows. Reopen under R17/R18 with a source-specified order-sensitive operation or a fresh square and divisor specified before inspection.
