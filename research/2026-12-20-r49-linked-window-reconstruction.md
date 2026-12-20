# R49 — Cross-module reconstruction of the R47 reciprocal window
20 Dec 2026. R03/R17/R18/R35/R43/R47/R48. Exact known-ciphertext reconstruction, retrospective constraints; no verified new plaintext. New work links two previously selected windows by distinct source-related sums and an alignment statistic. No claim of authentic source for the specific checksums. See prior R48 for original 1103 reminder, prior 1033/3301 Pythagorean legs, source and candidate history. All sequential plans state when the input was already known: [alignment](r49_plan.md), [moment enumeration](r49_moments_plan.md), [tail register](r49_tail_plan.md).

## A. Original-source audit (bounded)
Checked 35 text files in historical `scream314/cicada3301` archive (tree 10733feb487bb8beb9966d534727ee5897aa54fc), including year handoffs, Gematria, stage README and smaller stage messages, actual p15/other numerical-register material and magic squares. Exact decimal 1103 or 0x44F literal found in two community report files, `2013.md` blob b2709790becb66fe8d8ca00606199bd935d9b410 and [hints_never_used.md](https://github.com/scream314/cicada3301/blob/master/hints_never_used.md#missing-primes-on-telnet) blob 094dc58a82bdf01f522345ac529bf2e69b35a45f, both the *same* historical missing-prime list, not two independent records. The actual 180 listed values were parsed and matched exactly to primes ranks21..200. Last observed lower boundary71 (rank20), first resumed1229 (rank201), missing73..1223. 1103 at rank185 is first of last16 omissions. Selecting tail because of p15's 16 cells was retrospective, not an instruction explicitly present in original puzzle. No special mark on1103 in transcript; no literal standalone 1103 instruction found in bounded corpus. Larger files, binary assets, live services and unrelated logs not searched; original signed provenance not newly verified. Known 3301/1033/1033 square file verified same blob0cff0a94f16a8603443619b6338def411c9f7bd5; no literal1103. The exact source-list parse was conducted via pinned tool results, not included as copied corpus.

## B. Alignment and Pythagorean gate
Inputs: same nine pinned source JSON section objects as R48, tool-return blob IDs; actual p0–2 original section007 blob4f4df09248f83d14687da828e802b5767146ac97 and p15–22 010_mobius blob7f1c54d7b55f7f7043a250f86f3225d7cf571b1a. Run `python r49_align.py unsolved.json`, `python r49_moments.py unsolved.json`, `python r49_tail.py known.json unsolved.json r49_moments_results.txt` with Python3/NumPy2.3.5; same JSON format as R48 (section dir key, {sha,data}), no copied corpus committed. Rune indices0..28, one-based addresses, no Feoh skip.

R48 opening pos377 and Mobius below-grid pos185 have exact separation192, the unique even leg of integer right triangle with hypotenuse1033 (192²+1015²=1033²). Thus rank of1103 plus even leg of1033 reproduces pos377, which is also F14. This is an additional retrospective anchor-location identity. Freeze transfer to other square constant3301: unique even leg2940 gives global LP2 pos3125 (5^5), physical p12:192. Actual W608, T2/T3 forward344/305, reciprocal572/−1221, no checksum pass. The local192 coincidence noticed after test is not a pass. Neither offsets nor modulus retuned.

Compare direct additive differences at the two already selected seven-windows (Mobius−opening, modulo29): [2,2,2,14,27,25,25], signed +2,+2,+2,+14,−2,−4,−4. Three of six adjacent shift pairs equal, four total pair coincidences. Exact all1894 cyclic rotations of fixed Mobius body alignment:2/1894 have >=3 adjacent equal shifts;23/1894 have >=4 total coincidences;2/1894 satisfy both. This is descriptive conditional rarity after observing the pattern, not preregistered significance. Full 537-overlap alignment has only18/536 equal adjacent shifts vs rotation mean18.958 (upper.640); left8/183 and right7/345 similarly no consistent surplus. Prior/next 7 adjacent blocks reproduce0 and1 exact delta-vector positions, respectively. No extension or repeated key demonstrated. [Results](r49_align_results.txt).

## C. Linked integer moments and exact second ciphertext reconstruction
Observed, AFTER comparing the two known windows (do not mislabel as independent checksum source):
| Moment | Opening at377 | Mobius at185 | Difference |
|---|---:|---:|---:|
| Index sum |111|121|10|
| GP sum |419|457|38|
| Negative triangular sum W=sum x(x−1)/2 |1102|1173|71|

Exact interpretations: target index sum121=(pi(1103)−pi(1033))²; GP difference38=phi(1103)/29; W difference71=last listed prime before 2013 reported missing interval. These three relations were not stated prospectively. W=negative-triangle lane is equivalent to second raw moment when index total fixed, not a third independent representation of that moment. Neighbor pairs −7/+7 have GP deltas −122/−68 and W deltas −427/−222, no same-strength transfer.

Meet-in-middle all ordered 7-rune strings (29³ left,29⁴ right), count using fixed target moments and R47 negative binomial divisibilities91:
| Gate | Survivors |
|---|---:|
| Index121 and GP457 |11,408,502|
| Add W1173 |67,620 (30 distinct multisets)|
| Also negative T2 divisible91 only |720|
| Also negative T3 divisible91 only |689|
| Both negative moment divisibilities |12|
| Select maximum number of adjacent equal shifts against opening known group |1|

The 12 surviving ordered candidates have equal-adjacent-shift scores [0,0,0,3,0,0,1,0,0,0,0,0]. Unique maximizing candidate reproduces actual Mobius ciphertext (all7 indices). The heuristic uses pre-observed local shape, no exact shift values supplied; this is retrospective reconstruction of *ciphertext*, not discovery of unobserved data or decipherment. Exact candidate list and counts in [results](r49_moments_results.txt), ranking in [tail results](r49_tail_results.txt). The alternative candidate with same exact T2=910,T3=−2093 has shift score0. 100,000 globally F-fixed symbol relabels common to both windows gave GP delta38 in740, W delta71 in121, both3; target moments exact1, combined both+target0. These are conditional post-selection counts, not independent significance nor a valid global discovery probability. No independent source supplying constraints in conjunction authenticated. R03 original131040→1 ledger still missing.

## D. Final16 missing-prime test
The 180 omitted primes' final16 exactly start at1103 (p185) and end1223 (p200), matching p15 grid cell count16. Independently reconstructed printed grid's Fibonacci prime register as prior R48. Fixed actual Mobius body185..200, ascending missing-tail and established Fibonacci spiral order. Direct 16-index equalities tail prime mod29 / tail totient mod29 / tail minus Fibonacci prime mod29:0/1/0. Raw bigram score−3.8106, subtract tail prime−1 score−3.8979 (1199/1879 same-section windows at least this high), subtract tail−Fibonacci prime score−4.1036 (1752/1879 at least this high). Actual known p56 totient control85/85 exact; planted fixed key16/16, no decryption transfer. No phase, reversal or Feoh fitting. This closes specified tail-register readout, not all models. [Results](r49_tail_results.txt).

## Conclusion
Concrete new result is exact reconstruction of the known second seven-rune ciphertext through transparent linked moments plus a local shift-run criterion. The Pythagorean address link and 2013 last16 omission are additional exact historical cross-references. All key checksum identities were discovered after the two windows were visible; no original instruction connecting them authenticated. 3301 prospective address check, whole-overlap transfer, and tail register decrypt failed. Next independently derive a moment or phase for a fresh source-defined target; avoid widening fitted arithmetic families. No new plaintext.
