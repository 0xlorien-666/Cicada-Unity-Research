# Seeded generators keyed by Cicada's own timestamps — 2026-12-09

## Seeds (documented, primary source)
`pgp_times.py` parses the signature packets of every Cicada PGP-signed message in the archives
(ibot/messages 2012–2017, LP 2014 image signatures). 64 signatures → 54 unique Unix creation times,
1325735163 (2012-01-05 03:46 UTC) … 1491348208 (2017-04-04 23:23 UTC). Plus 00:00 UTC on Jan 4 and Jan 5,
2012–2017. 64 seeds total, listed in `pgp_times.json` / `seed_battery.json`.
Caveat: a signature time is when the message was signed, which can differ by minutes/hours from the post time.

## Generators (`gens.py`, 32)
Python random (randrange, random()*29, string seed), numpy RandomState and PCG64, glibc rand() (checked:
srand(1) → 1804289383), MSVC rand (checked: srand(1) → 41), Java Random.nextInt(29);
MD5/SHA-1/SHA-256/SHA-512 × {hash-chain bytes mod 29, chain digest mod 29, counter-mode digest mod 29}
× {seed as decimal string, seed as 4-byte big-endian}. 2,112 candidate streams.

## Test (`seed_battery.py`)
Key restarts at each unsolved section and at each page (55 targets, first 200 runes), 4 sign/atbash
conventions, interrupt+reroll-aware Viterbi (deep/viterbi2). z against 400 random keys.
- Positive control: LP1 "Loss of Divinity" plaintext encrypted with glibc/1390117172 + F interrupts +
  81 % reroll → true stream z = 17.0, rank 1 of 2,112; next best 4.2.
- LP2: best single hit z = 4.70; look-elsewhere calibration with 2,112 random fake streams gives
  per-run maxima 3.5–4.2 over 24 runs, and the 196 real runs top out where that extrapolates. Top hits are
  all different seeds/generators/pages: noise.
- Consistency (`by_family.py`): mean z over all 55 pages per (generator, seed). Best = 1.336
  (sha256_bytes_be4, 1357257600); 300 random streams reach 1.342. No generator family is elevated.

## Verdict: NEGATIVE (documented) for these 2,112 streams under section/page restart.
Not covered: seeds at other precisions (ms, local time zones), other languages' PRNGs (PHP mt_rand,
Perl, Ruby), a stream that starts before LP2 or continues across sections at unknown offset, keyed
ciphers (AES/RC4 with timestamp-derived keys), a seed combined with a passphrase.
