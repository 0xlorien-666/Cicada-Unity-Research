# The supplied report's cipher form, independently checked (11 Dec 2026)

Source: `previous/liber-primus-lp2-report.md` inside Cicada_3301_Master_Research_Pack_2026-12-11.zip.
Claim: c_u = c_{u-1} + GP(p_u) + X_u (mod 29) — each cipher rune = previous rune + the letter's PRIME + key.
Claim: in U15 (Möbius) the key repeats as a delay line X_u = X_{u-28} + 24 for u mod 80 in [8,36).

## Verification with our own loader and code (`verify_u15.py`) — DOCUMENTED
- Blind scan of all 60 lags × 29 shifts over the whole of U15, with no frame assumed, under the
  prime-difference form: the single best pair is **lag 28, shift 24** (rank 1 of 1,740, z 4.4).
- The same scan under the ordinary letter-index (Vigenère) form puts (28, 24) at rank 1,482 of 1,740.
  The Vigenère form's own best (lag 1) is just the doublet-suppression artifact.
- Phase scan of the 28-wide window inside the 80-cycle: best start is **u ≡ 8**, exactly the report's frame,
  with u counted from the first heading rune (our section array starts there).
- Inside the frame: 651 pairs, LLR +25.0; outside: 1,223 pairs, LLR −39.6.
Conclusion: the report's equation and the U15 delay line reproduce independently.

## Consequence for our earlier work
Every decoder we ran on LP2 assumed c = p ± k on letter indices. Under the verified form those batteries
(number-theory streams, φ/prime ladder, page-56 family on Hollow, PRNG/hash seeds, book-internal keys)
were testing the wrong equation, so their negatives do not carry over. Key-free statistics (flat IoC,
doublet suppression, word lengths) are unaffected.

## Seeds re-run under the correct form (`ddecode.py`, `seed_battery_diff.py`) — NEGATIVE (documented)
Decoder: Viterbi over key offset with the report's doublet re-draw and non-consuming zero keys, scored by
the English distribution of prime residues (forbidden residues 4, 6, 26, 27, 28).
Control: LP1 text under the report's form (re-draw 84.5 %, zero coins 3 %) → z 19.2, rank 1 of 12,042.
12,042 streams = 32 generators × key modulus 29 and 30-folded × (64 Cicada signature/date seeds +
~110 book numbers, Gematria sums and SHA prefixes + 43 book strings); sign ±; 55 targets (every unsolved
section and page start, first 250 runes).
- Best single hit z 5.12 (expected max over ~1.3 M tests ≈ 5); top hits all different seeds/pages.
- Best mean over all targets 1.090 vs random rows mean 0.562, sd 0.153 (expected max over 12k ≈ 1.16).
This extends the report's coverage (which stopped at seeds 0–999,999) to the large timestamp/hash seeds.

## Observation (speculative, retrospective)
The report's three program shifts 24, 15, 12 are the prime residues of S (53), L (73), EO (41);
the report itself notes 24 ≡ 3301 (mod 29). Found after looking; no test.

## Formula / number-theory keys under the correct form (`formula_diff.py`) — NEGATIVE (documented)
18,441 streams: 841 linear keys a·i+b; 49 other streams.py keys (primes, φ(p), every-5th prime, Fibonacci,
Lucas, digits of π/e/√5/golden ratio in base 29, powers, figurate numbers, 3301) at offsets 0–199; 13 prime
families (φ(p), p, φ²(p), φ³(p), σ(p), φ(p+1), λ(p−1), primitive roots, p_(p_n), prime gaps, (p−1)², running
φ sum, cycling the 29 GP primes) starting at prime #0–299, mod 29 and mod 30 folded; sign ±; 55 targets.
Control: φ²(p) mod 30 from #37, LP1 text, report's encryption → z 18.2 (ranks 1–3 are near-identical streams).
- Single-target maxima: 5.70 (lin 10i+7, Möbius p4), 5.22, 5.02 … — expected max over ~2 M tests ≈ 5.
- Best mean over all targets: lin 3i+22, 1.413. `lin_check.py` shows linear keys are inflated by the decoder
  itself: on shuffled pages linear keys reach 1.86 and on pure random ciphertext 1.62, against 1.31–1.48 for
  random keys. So the linear "winner" is a decoder artifact, not a signal.
The page-56 family (φ of consecutive primes) and its ladder relatives do not decode any unsolved page start
under the report's equation either.
