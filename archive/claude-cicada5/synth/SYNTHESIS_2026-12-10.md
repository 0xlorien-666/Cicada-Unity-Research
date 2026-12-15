# Synthesis pass — 10 Dec 2026

## New experiments this pass
1. **Is the anti-double rule word-aware?** (`synth/doubles_boundary.py`) — No. Surviving doubles inside words
   0.71 %, across '-' 0.88 %, across sentence marks 1.09 % (chi² p = 0.55). The rule runs on the continuous rune
   stream, ignoring word breaks. (documented)
2. **Was the rule applied to the Latin letters instead of runes?** (`synth/latin_doubles.py`) — No. Prediction:
   multi-letter runes (TH, EO, NG…) would keep their doubles and letter-collision pairs (TH→H, T→TH…) would be
   suppressed. Observed: single-letter doubles ratio 0.22, multi-letter 0.21, collision pairs 1.10 (normal).
   Every rune is suppressed equally (~0.2×). (documented)
3. **Hollow (54–55) vs An End (56)** — doubles: Hollow 3/306 (exp 10.6, deficient like all LP2),
   An End 2/84 (exp 2.9, normal like LP1). Confirms Hollow is in the LP2 family, not the page-56 family. (documented)
4. **Key reuse ("depth") between pages/sections** (`depth/`) — would catch ANY generator restarted with the same
   seed, whatever the algorithm. Power check (`depth/power.py`): two LP1 texts under one key give kappa z = 4.4
   with no interrupts, but only 0.5 with F interrupts and 0.4 with interrupts + re-roll. Bigram joint
   decoding and forward-likelihood versions also fail their controls under re-roll drift.
   → Key reuse can NOT be tested with these tools; LP2 scans show nothing above shuffled anyway
   (max z 6.0 vs 5.6 shuffled over 119k tests). Status: OPEN (untestable as built), not excluded.
   Side note (plausible): interrupts + re-roll are exactly what kills classical depth/kappa attacks.

## The constraint picture (all passes)
- LP2 = additive mod-29 cipher on the rune stream, real English word breaks, English word lengths.
- F interrupts (plaintext F left in clear, key not advanced) — inherited from LP1.
- Anti-double rule ≈ "re-encrypt with the next key value if the rune would repeat", fires ~80 %, uniform over
  runes, word positions, sections. LP1 (incl. page 56) does NOT have it; every LP2 section incl. Hollow does.
- Key: uniform values, uniform in-word steps, no period ≤ ~40, not English (IoC), not plaintext/ciphertext
  autokey, not a smooth formula at any offset (primes, φ, Fibonacci, linear, digits of π/e/√5 base 10/29).
- Not: 890 constant/number-theory streams, 45k totient/prime variants, 52k ladder variants (φ², φ³, σ, λ,
  primitive roots, prime-indexed primes), 2,112 PRNG/hash streams seeded with Cicada's signature times,
  hash chains from book words/numbers, LP1/LP2 text as running key, mod-28, transposition configs.

## What that leaves (ranked)
1. **Keyed generator / stream cipher with a secret seed** (plausible). Fits every statistic. The seed could be
   a passphrase that is not in the book (e.g. on the never-found "page that hashes to…"). If so, the book alone
   cannot yield it.
2. **One-time-pad-like long random key** (plausible) — same consequences as 1.
3. **Generator seeded from something in the book we haven't turned into a number yet** (speculative):
   the red drop-cap string, the page-15 square, the five-dot figure, heading words — only some tried.
4. **Non-additive per-rune cipher** (speculative): affine/multiplicative mod 29 with a random multiplier per
   rune would look identical on every test we have; the additive-only batteries would miss it.

## Most useful next experiments
- Seeds from the drop-cap string / square / headings into the same 32 generators (cheap, uses `seeds/`).
- Extend generators: PHP mt_rand, Perl rand, Ruby, .NET, and the seed in milliseconds/local time.
- Build an affine-aware decoder and re-run the formula families (to close hypothesis 4).

## 5. Book-derived seeds into the 32 generators (`seeds/book_seeds.py`) — done this pass
3,813 streams: book numbers (3301, 1033, 1440, 384, 409, 761, 2262, 3299, 1595277641 …), the page-56 hash
(as integer, halves, hex string), the red drop-cap string (Latin, index list), LP1 keys, section/heading words,
plus each word's Gematria sum and SHA-256 prefix. Control: "DIVINITY" seed → z 17.9, rank 1 (next 3.7).
- Best single page hit z = 5.07 (noise level for 3,813 × 55 × 4 tests).
- Best across all pages: sha512 hash-chain bytes, seed 2078 (= Gematria sum of the letters in the page-56 hash),
  mean z 1.418; 1,500 fresh random streams top out at 1.321 (rank 1/1501, ~3.9 sd); its 60 shuffles give 1.05,
  so the order mattered. BUT: look-elsewhere over 3,813 candidates gives p ≈ 0.2, and an independent scorer
  (direct decryption of each page's first 24 runes, no Viterbi) puts it at z 1.27, rank 296/3001.
  A real key would decode every page start to English (control z ≈ 17). Verdict: fluctuation. NEGATIVE.
