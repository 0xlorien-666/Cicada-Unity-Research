# 2013 "Cicada OS" files: obtained and examined (9 Dec 2026)

## Where the files came from
| item | source | check |
|---|---|---|
| 3301.iso (136,398,848 bytes) | connortumbleson.com/uploads/2024/01/3301.iso, the download used by `iBotPeaches/cicada_3301/scripts/download_iso.sh` | MD5 **74062dee4093c6ca0340cda23f0e994b**, matching that script's expected hash |
| wisdom, folly | inside the ISO's boot image `BOOT/3301.IMG`, in `/tmp` | identical to the copies in `rtkd/iddqd/2013/02` (SHA-256 7e5ec097…385a) |
| telnet transcripts (`hello`, `clue`/`hint`, `primes`) | `iBotPeaches/cicada_3301/other/Onion_emiwp4muu2ktwknf_Telnet.md` | community archive; the `clue` decode below verifies against the ISO |

These are community archives, not Cicada's own servers (long gone). The MD5 match and the signed messages inside are the only authenticity checks available. The PGP signatures weren't verified here, because Cicada's public key isn't in this workspace.

## ISO contents (`extract_iso.py`)
- **`AUDIO/761.MP3`:** 4,010,732 bytes.
- **`DATA/_560.00`:** 3,992,970 bytes.
- **`DATA/560.13`:** **118,818,811** bytes, a palindrome.
- **`DATA/560.17`:** **1,183,811** bytes, a palindrome.
- **`BOOT/3301.IMG`:** the boot image (Tiny Core Linux initramfs, 1,201 files; `initrd.py`).

## What the boot image adds (Cicada-specific files only)
- **`/usr/local/bin/cicada`:** clears the screen, runs `prime_echo`, prints `message.txt`, waits 10 s, reboots.
- **`/usr/local/bin/prime_echo`:** prints all 464 primes from 2 to 3301, **10 per line**, with a **2-second pause only after 1033 and 3301**.
- **`message.txt` / `.asc`:** "@1231507051321 / The key is all around you. / Good luck. / 3301" (PGP-signed).
- **`/tmp/wisdom` and `/tmp/folly`:** two identical 3,368-byte files (3,368 = 8 × 421). **No script on the system references them.** `/tmp/aberr` is a stock Tiny Core file, empty.

## The telnet clue, reproduced (`telnet_xor.py`)
- **Method:** the `clue`/`hint` hex blob XOR `DATA/_560.00` at offset 0 (the offset the server printed) gives a PGP-signed message: "You can't see the forest when you're looking at the trees. Good luck. 3301."
- **Documented:** this confirms the ISO copy matches the telnet server's data.
- `hello` is already plain text (a signed "Very good… xsxnaksict6egxkq.onion" message).

## The `primes` anomaly, explained further (new)
- **Same order as the boot program:** the telnet list is in prime_echo's order, which lays the primes out **10 per line** (46 full rows plus a final row of 4).
- **The missing primes are whole rows:** 73 to 1223 are primes #21 to #200, which is exactly **rows 3 to 20** of that 10-wide table.
- **The two double spaces sit at row edges:** one after **29**, the end of row 1, and one after **3257**, the end of row 46, just before the last row (3259, 3271, 3299, 3301).
- **So the telnet output is the boot table** with rows 3–20 cut out and two row breaks left showing.
- The "forest/trees" hint plausibly refers to reading this **as a table**, not as numbers. **Speculative**; what the table is meant to reveal is still unknown.

## wisdom / folly analysis (`wisdom_scan.py`, `wisdom_lag.py`)
- **Content:** entropy 7.94 bits per byte, and a uniform byte histogram (χ² p = 0.16). Encrypted or compressed-looking data, with no file signature. Not OpenPGP (gpg finds no packets).
- **XOR against every offset** of `_560.00`, `560.13`, `560.17` and `761.MP3`: no readable text and no real file signature. Best 47/64 printable bytes is chance over about 128 million offsets; the 2-byte gzip "hits" are also expected by chance.
- **Repeating-key check:** one lag stood out, 341 (26 byte matches vs 11.8 expected). 341 is also the SHADOWS entry of the 1033 magic square. But it doesn't repeat at 682, 1023 or other multiples. Against the maximum over all 1,600 lags on shuffled data, **p = 0.15. Noise.**
- **Documented:** wisdom/folly is not a simple XOR of any 2013 file, and has no repeating-key structure. Something else is needed: a cipher and key that haven't been identified, possibly AES or similar keyed by a phrase.

## Leads that remain
1. **The `primes` table:** rows 1–2 and 21–47 are kept. Use the row and column structure, not the values: for example, row numbers, column of 1033 or 3301, the 2-second pauses.
2. **wisdom/folly:** try candidate symmetric-cipher passphrases taken from Cicada texts (OpenSSL/GPG-style key derivation), once a hint for the method turns up.
3. **The palindrome file sizes** (118818811 and 1183811) and `_560.00`'s size (3,992,970) as numbers.

## Deep pass (later the same day)
### wisdom / folly password attack (`wisdom_crack.py`)
- **Size clue:** 3,368 bytes is **not** a whole number of 16-byte blocks (3,368 mod 16 = 8). So it isn't AES in a block mode. It fits an **8-byte block cipher** (DES, 3DES, Blowfish, CAST5), which is exactly the size OpenSSL produces for 3,360 bytes of plaintext plus padding. A stream cipher also fits.
- **Positive control:** a 3,360-byte text encrypted with `openssl enc -des-ede3-cbc -nosalt -md md5 -pass pass:folly` comes out at exactly 3,368 bytes. The script recovers it, and likewise a Blowfish/SHA-256 one keyed with "DIVINITY".
- **Attack:** 584 passphrases (Cicada words and phrases, numbers, onions, file names, Blake and Ecclesiastes "wisdom/folly" lines, magic-square words; several letter cases). Key derivation: OpenSSL EVP_BytesToKey with md5, sha1 and sha256, no salt. Ciphers: 3DES, DES, Blowfish and CAST5 in CBC (IV from the key derivation, and a zero IV), ECB, CFB and OFB; AES-128/256 in CTR, OFB and CFB; RC4.
- **Result:** 49,056 decryptions. **No hit.** No valid-padding decrypt was readable, and none had a file signature.
- **Plausible:** a passphrase not on the list, or a different tool, or a key that comes from a later stage.

### The primes table as a key (`primes_table_keys.py`)
- **Keys:** the telnet list and the full list, read by rows, by columns and reversed; values p and p−1; every starting point. 4,488 keys through the interrupt + re-roll decoder.
- **Result:** best −4.59 (page 7) and −4.60 to −4.72 for the sections. **Negative.**

### Cicada's 2013 "BASE29" command (from the signed TCP-server task)
- **The spec:** `BASE29 3301` → `3QO`, so Cicada's base-29 digits are **0–9 then A–S**. 3301 = 3·29² + 26·29 + 24 = [3, Q, O]. 1033 = [1, 6, I].
- **Documented:** in January 2013, before the Liber Primus existed, Cicada already worked in base 29, the size of the rune alphabet.
- As keys these are only 3 digits long, so they would repeat with period 3, which the period tests have already excluded.
