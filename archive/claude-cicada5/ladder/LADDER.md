# Ladder extrapolation for pages 54–55 (10 Dec 2026)

Idea (Lorien): read the end of the book backwards as a ladder.
p57 = plain runes (no operation) → p56 = key φ(pₙ) → p55 / p54 = the next rung.

Rungs tested (`ladder.py`), each starting at any prime index 0–1999, forwards and backwards:
φ²(p)=φ(p−1), φ³(p), φ⁴(p) (totient applied again), σ(p)=p+1, φ(p+1), Carmichael λ(p−1),
smallest primitive root, prime-indexed primes p_(pₙ) and φ of them, prime gaps, (p−1)², running sum of φ(p).
Also pages 56/57 plaintext and 56 ciphertext as a running key at every offset, forwards and backwards.
52,707 keys; decoder handles skipped F and the 81% re-roll; 4 sign/atbash conventions.

Controls:
- synthetic page (LP1 text, key φ²(p) from prime #37, skipped F, re-rolls): found exactly, −2.80.
- real page 56: English level (−2.65; top slot taken by a degenerate self-key, the true φ key is the known −2.72).

Results (English ≈ −2.7; noise ≈ −3.8 for short units, −4.5 for long):
- p54: −4.46 (noise)   - p55: −3.76 (same as the earlier noise level; 2/20 shuffles beat −3.77)
- p55+54: −4.55        - p54 reversed: not finished (the workspace restarted mid-run)
Verdict: NEGATIVE (documented) for every rung listed.
