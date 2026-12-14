# Trying the uploaded "things" (8 Dec 2026)

## What arrived
- `Cicada_ELIAPE.pdf`: byte-for-byte the same file as the 6 Dec upload. Nothing new to check.
- `statements_only.tar.gz`: 41 Lean 4 / Mathlib files, 7,424 lines in all. Each one states a major open problem in number theory or geometry: abc (three versions), Szpiro, the Torsion conjecture, Serre uniformity, Lang–Silverman, Effective Mordell and Faltings, Bombieri–Lang, Vojta, Zilber–Pink, the Extended Riemann Hypothesis, Skolem and others.
  - **Every file ends `theorem statement : Statement := sorry`.** In Lean, `sorry` means "no proof given." These are statements only, with no proofs.
  - None of them mentions Cicada, runes, 3301 or the Liber Primus.
  - No Lean toolchain or Mathlib is installed here, so I didn't type-check them.
  - Proving any of them would mean settling a famous open problem. That isn't something a session can do. Most of them are about elliptic curves and heights, so I used them as a source of elliptic-curve ideas to test on the cipher.

## Test 1: are Cicada's primes elliptic-curve conductors? (`conductor.py`, `conductor_np.py`)
- I searched about 96 million Weierstrass equations with |a4|, |a6| ≤ 2000 for a curve of conductor exactly 1033 or 3301.
- Controls: the known curves of conductor 11 (11a1, 11a3) and 37 (37a1 and others) were all found.
- **No curve of conductor 1033 or 3301 turned up.**
- LMFDB, which lists every curve with conductor up to 500,000, confirms it: there are **no elliptic curves over Q with conductor 1033 or 3301.**
- **Documented:** Cicada's primes are not "curve numbers" in this sense. That closes off one elliptic-curve route.

## Test 2: the "elliptic totient" key (`elliptic_totient.py`)
- **Why it's natural:** Cicada solved page 0.16 with φ(p) = p − 1, which counts the non-zero numbers mod each prime. The elliptic-curve version of that count is #E(F_p) = p + 1 − a_p, the number of points on a curve mod p. Your Szpiro/abc files are built from the same ingredients (discriminants and reduction mod p).
- **What I tested:** 1,872 key streams: #E(F_p), a_p and #E(F_p) − 1, mod 29, prime by prime. They come from all 622 curves y² = x³ + ax + b with |a|, |b| ≤ 12, plus 11a1 and 37a1. Each was run on every unsolved chunk and on the continuous text, in 4 decrypt modes.
- **Control:** φ(p) on solved page 0.16 scores −5.45 with the same scorer, so the test can detect a real hit.
- **Result: no hits.** The best score was −6.32, which is noise; a hit needs better than −6.0.
- **Documented:** the elliptic point count is not the key, at least for small curves.

## Running total for the session
| family | decrypts | result |
|---|---|---|
| Number-5 streams, word keys, autokey, running key, decimation | ≈ 5.5 M | none |
| Flipped page reading (from the dot figures) | ≈ 13 M | none |
| Elliptic-curve point streams and EC alphabets over F₂₉ | ≈ 43 M | none |
| Elliptic totient #E(F_p), a_p | ≈ 0.5 M | none |

What has been established: the dot figures (one five-dot figure shown flipped, on a level ellipse), 28 elliptic curves over F₂₉ with exactly 29 points, and no curve over Q with conductor 1033 or 3301.
