# R31 · WEATHER continuation audit · 2026-12-18

**Negative transfer. No verified new plaintext.** Related threads include R18 (operator schedule), R03 (377–383) and R01 (repeat suppression).

## What reproduced

The supplied reading “AS I GO THE WEATHER TURNS COLD I MAY CRY NOW” uses 31 distinct cells. Only 27 lie in the 68-cell interval 349–416. The route changes keys seven times including initialization. It visits 377–380 for COLD and leaves 381–383 out of that original word. This does not resolve R03.

| Proposed block | Start | Step | Subtract mod 29 | Runes |
|---|---:|---:|---|---:|
| AS I GO THE |349|1|25 10 28|7|
| WEATHER |365|1|14 14 10|5|
| TURNS |370|−27|8 21 5|5|
| COLD |377|1|8 21 2|4|
| I MAY |393|1|10 14 11|4|
| CRY |400|1|5 5 1|3|
| NOW |416|−27|19 5 5|3|

Keys restart in each block. The supplied J has index 11. Replacing it by 10 from C F C gives the desired opening. That substitution was fitted after seeing the phrase. Three freely chosen shifts always fit three letters. The X I M / X J M observation on pages 54–55 has no independently specified decoding order.

## Predictions and controls

- Starting after 416, jump 7,16,7,16. Rotate the last key one position right per three-rune block and read forward. Output was **T EA AE E T L T TH I A B G**. The first start is 423.
- Include both gap phases, all 16 choices of +1 or −27 for four blocks, and three key rotations (right, left, unchanged). The best of 96 scored −3.767, below all 158 overlapping 12-rune windows on solved LP2 pages 56–57 (median −2.619). Of 5,000 shuffled inputs, 3,334 matched or exceeded that best score. Some paths reuse known cells. Earlier exploration already touched this area, so this is an exploratory continuation test.
- Apply the same four-block Feoh construction to every pair of F runes 14 positions apart. Center 346 yields the fitted 21 runes at −2.662. Centers 487 and 619 give −5.364 and −4.840. Neither reproduces readable text. The formula uses the first center’s two neighbors, the second center’s outer difference and modular mean, and the two exterior key runes ten positions upstream. See feoh() for exact offsets.
- Fit an affine map over integers modulo 29 from the three current shifts plus a constant to the three next shifts and start displacement. Four independent transitions uniquely determine this map. From I MAY it predicts shifts 24,26,8 and displacement 17. CRY requires 5,5,1 and 7. This rules out that entire fixed affine family with only the present key as state.
- Require TURNS and COLD with period-three keys sharing their first two shifts. Search all valid starts on the linear stream and both signs of 1,3,9,14,26,27,28,81 separately for each word. The one observed match survives. Among the same 5,000 shuffles, 38 qualify at gap 7 and 843 when the gap may be 1–28. This sensitivity analysis does not adjust for all prior phrases or methods. Uniform shuffles preserve rune counts but destroy R01 adjacency structure. The percentages are not probabilities of authorship.

## Reproduction

Run [r31_weather.py](r31_weather.py) with Python 3 and NumPy 2.3.5. Supply a local checkout of [cicada_tools at 717625c](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71) as the only argument. The script validates the canonical JSON digest and reads data only. No external code is imported from the checkout.

LP2 pages 0–2 are concatenated in page order. Positions start at 1, indices at 0. A 27-column grid fills across rows. F counts as zero and consumes a shift. Ignore non-runes. Use source-specified interruptions only for solved controls. LP1 sections 0–6 train the smoothed rune bigram model with eight marginal pseudocounts per row. Each score is mean natural log transition probability. Each shuffle series uses NumPy default_rng(3301).

**Reopen under R18** when a source-derived rule specifies address, direction, block length, key and reset policy before choosing the next passage. Test a planted positive control and a previously untouched block. Preserve the supplied reading as a crib only.

## Repository cross-check

The [frontier results](../archive/2026-12-14/cicada_unity_frontier_results.txt) and [two-leads audit](../archive/library/cicada_two_leads_results.txt) confirm page lengths 262, 266, 201 and the original 377–383 boundary. TURNS ends at the final rune of page 0. NOW begins at the last rune of word 410–416. These endpoints are observations after selection.

For R03, applying the COLD key through 383 gives C O L D EO M B. The independent comparison word at 534–540, also GP 419, gives N L E S T S J. The four historical prefix alternatives J Y, P A, A P and Y J produce O C, C O, T NG and E M before the same L D EO M B tail. Picking C O because it spells COLD would import the proposed answer. The missing ordered 131040-to-one derivation remains unresolved. To reproduce, subtract (8,21,2,8,21,2,8) modulo 29 from each seven-rune index vector.

R07 already tested ternary shuffles. R29 concerns a known interruption on solved page 56, not a universal rule for all F runes. R30 covers punctuation resets. R21 maps physical pages 54 and 55 to stream segments 53 and 54. Prioritize R17 physical evidence and R18 before expanding this search.
