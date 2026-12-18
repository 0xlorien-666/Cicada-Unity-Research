# R37 · Red markers and Feoh parity · 2026-12-19

**Negative transfer, exploratory parity pattern.** Follows [R36](2026-12-19-line-joins.md). No plaintext. See [advance plan](2026-12-19-r37-plan.md) and [switch plan](2026-12-19-r37-switch-plan.md). R01 repeat suppression and R29 solved interruption are prior findings.

## Frozen tests

One-based page-local starts 99 and 156 on LP2 pages 38 and 39. Indices 0–28 including F=0. T2,T3 use zero-based binomial weights as in R35. Require both values divisible by 91. A join is a single-dot word separator immediately next to a newline.

| Operation | From 38 | From 39 |
|---|---|---|
| Original | 637,637 | 546,637 |
| Reverse first 189 runes | 540,519 | 819,846 |
| Reverse whole page | 426,427 | 436,412 |
| +189 continuous | 312,286 | outside |
| −189 continuous | 535,639 | 342,303 |
| First and fifth interval counts instead of offsets | 461,437 | outside |

None of eight valid new windows passed or crossed a join. The second interval-based start is 139+129=268, beyond page 39. The R36 digit counts are offsets within their pages, not interval lengths.

## The five intervals

The red digits and ending red separator in [section 013](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71/liber_primus/013_cuneiform) occur after 845,984,1075,1173,1269,1398 runes from the start of page 33. Thus the five intervals are 139,91,98,96,129. Their sum is 553 = 79×7. The next interval up to page 39's large three dots is 161 = 23×7. Boundaries at digits 2,3,4 share residue 4 modulo 7. Digits 1 and 5 have residues 5 and 2, respectively.

The four joins between numbered intervals have zero identical adjacent pairs. With 12 repeats in 1679 gaps this is expected in 97.17% of uniform four-gap selections. For the 553-rune block there is one adjacent match and 13 matches seven positions apart. Sliding the same block around the entire 1680-rune section gives counts this low or lower for 464 and 698 of 1680 starts respectively. No evidence here for a seven-column repeat rule.

## Post hoc observation

Count F from the beginning of page 33 up to and including the rune before each page's single-dot line join. Row breaks carrying a period or multiple dots are excluded. F counts are 3,9,17,25,27,35,39. Only F among the 29 symbols maintains constant parity. Restarting at page tops yields 3,0,2,6,0,2,3. Elsewhere 9 of 14 unsolved pages with a single such join have odd counts when reset at section starts.

An exact dynamic program moves the join to one internal line break per page while preserving rune streams. Of 13,310,000 assignments, 134,400 have all F counts odd, 2,275,308 allow any one rune always odd, and 3,960,892 allow any one rune always odd or always even. Removing breaks at periods and digit offsets gives 51,200, 971,702 and 1,661,674 of 5,488,560. These nulls ignore word wrapping and exploratory selection. Do not treat 1% as a discovery probability.

## Direction-switch test

Keep F in position and apply either reversal or negation modulo 29 to alternate non-F runs, in both phases. The best of four scores −4.933 versus raw −4.963 and solved controls −2.647 and −2.612. None beats all other marker choices. Additional centered negation around each control symbol does not change the conclusion. All four F tests undo themselves on planted page 57. The comparison uses R31's LP1-trained smoothed bigrams. Only R31's reference decodes use their specified interruptions. No later key search.

Run [r37_markers.py](r37_markers.py) with Python 3.10+ and NumPy 2.3.5. Supply the pinned checkout's liber_primus directory, then the checkout root. Both data digests are checked. The first argument also accepts an ordered JSON list of the same page records. Reopen R17/R18 with an independently specified action for the phase before scoring more data.
