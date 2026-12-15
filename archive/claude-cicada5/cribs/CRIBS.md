# Small-word cribs and key steps (9 Dec 2026)

Scripts: `smallword_cribs.py`, `key_steps.py`.

## 1. Small-word crib search (new tool)
- **Basis:** LP2's word breaks are real. Its **906 one- and two-rune words** (302 one-rune) hide English A/I (A 58%, I 31%) and THE, TO, OF, IN, IS, IT, ON, BE…
- **Method:** for a candidate key stream at **any offset (0–20,000)**, score each small word by how English its decrypt is. Sum the scores over windows of 10 small words, so local alignment survives skipped F's and re-rolls. It runs in seconds, so offsets no longer need guessing.
- **Positive control:** LP1 English + φ(prime) key from prime #777, with skipped F's and an 81% re-roll. The true family is found (score **25.2**, at the right offset region). A wrong family scores −5.1.
- **LP2:** φ(prime), primes, n, n², triangular, Fibonacci, φ(n), and the digits of π, e and √5 in base 10 and base 29, each at every offset and convention. Best **16.0** (e, base 10), against **14.9** best on shuffled LP2. **Negative.**

## 2. Key-free: how the key steps inside a word (`key_steps.py`)
- **Principle:** inside a word, c₂ − c₁ = (p₂ − p₁) + (k₂ − k₁). English letter steps are very uneven. So any key whose *consecutive steps* are uneven leaves a visible imprint in the cipher steps:
  - prime or totient streams (prime gaps are small and even);
  - progressive or linear keys;
  - short repeating keys;
  - slowly varying keys.
- **Controls:**
  - English + φ(prime) key (simulated): step imprint clear with only 66 two-rune words (p = 0.0006).
  - Real p56 (totient stream): p = 0.011 with just 10 words.
  - Koan 2 (Vigenère): p = 4·10⁻⁵.
  - Plaintext: p = 10⁻³².
- **LP2:** 604 two-rune words and 9,068 in-word steps. Apart from the missing step 0 (the no-repeat rule), the **steps are uniform**: 2-rune p = 0.69, in-word p = 0.15.
- **Verdict (D, key-free):** consecutive key values in LP2 behave like **independent random draws**. That rules out, at any start, offset or interrupt pattern:
  - prime, φ(prime), and gap-based streams (p56's method family);
  - linear and progressive keys;
  - any slowly varying key.

## What the LP2 key must be (cumulative, all key-free or broadly tested)
- **Uniform values, with random-looking steps from one rune to the next.**
- **No repeat with period up to about 40.**
- **Not a fixed function of the previous cipher rune.**
- **Not English or any book** (IoC test), **not word-aligned**.
- **Plus the layers on top:** skipped F's and a re-roll that fires about 81% of the time when a rune would repeat.

Such keys come from **pseudo-random or cryptographic generators**: a hash chain, a stream cipher, digits of a constant in a base not tried, or a long random key. Formula families (primes, totients, Fibonacci and the like) are out. If the key is a hash or PRNG output, it can't be recovered without its seed. The book's numbers (squares, drop caps, 1033/3301, page 56's hash) are the candidate seeds; the hash chains tested so far were seeded with a few of these and failed.
