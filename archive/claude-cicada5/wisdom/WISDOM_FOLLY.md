# /tmp/wisdom and /tmp/folly — full dossier (12 Dec 2026)

## Provenance (documented)
- Inside `BOOT/3301.IMG` (gzip'd cpio initramfs, Tiny Core Linux) on the 2013 Cicada ISO, 3301.iso
  (136,398,848 bytes, MD5 74062dee4093c6ca0340cda23f0e994b; copy from connortumbleson.com).
  The disc was the January 2013 puzzle stage (puzzle began 4 Jan 2013).
- Byte-identical to the copies in community archive rtkd/iddqd `2013/02/`.
- No script, init file or binary on the system references either name.

## Metadata from the cpio archive (documented, new)
| entry | inode | mode | owner | size | mtime (UTC) |
|---|---|---|---|---|---|
| /tmp (dir) | 180295 | 1777 | 0:50 | — | 2013-01-03 01:25:10 |
| /tmp/aberr | 140047 | 0666 | 0:50 | 0 | 2012-12-27 08:37:53 (stock Tiny Core) |
| /tmp/wisdom | 142199 | 0644 | root:root | 3368 | **2013-01-03 01:23:42** (1357176222) |
| /tmp/folly | 175906 | 0644 | root:root | 3368 | **2013-01-03 01:25:10** (1357176310) |
Different inodes, one link each: two separate files, not a hard link. folly is 88 s younger than wisdom and its
time equals /tmp's own mtime, which fits `cp wisdom folly` (or writing folly last) — plausible, not provable.

Build timeline of Cicada's own files (all other 1,192 entries are stock, 2012-12-27):
- 2012-12-30 00:00:02 /etc/init.d changed · 00:31:01 `prime_echo` built
- 2013-01-02 12:02:16 `cicada` launcher script
- 2013-01-03 00:08:46 `message.txt.asc` · 00:08:57 `message.txt`
- 2013-01-03 01:23:42 **wisdom** · 01:25:10 **folly** — the last things put on the system, ~75 min after the message.

## Content statistics (documented)
- 3,368 bytes = 8 × 421; 3,368 mod 16 = 8 (fits an 8-byte block cipher — DES/3DES/Blowfish/CAST5 — or a stream
  cipher; not AES in a block mode).
- MD5 0c7d18e82cdac189d165706db4064a84 · SHA-1 a2feecd1b16d1507fcca96f99e4620f3a112d520
- SHA-256 7e5ec097728197f5c0dba0729980565658fba486965809ffa25e3910a31c385a
- Entropy 7.938 bits/byte; all 256 byte values present; χ² 277.6 (df 255, ordinary); bit balance 0.5007;
  zlib cannot shrink it; no repeated 8- or 16-byte blocks (no ECB tell); no file signature; not OpenPGP packets.
- First bytes: bf 53 c0 cc 9f 66 93 8e 80 43 e8 c4 be 9f 23 28 … Last: … 96 fe ae e4 0f ee 31 3c
- Full dump: `wisdom_hexdump.txt`.

## Attacks so far (all negative, all with positive controls)
- XOR against every offset of _560.00, 560.13, 560.17, 761.MP3 (y2013/wisdom_scan.py).
- Repeating-key / lag structure: best lag 341, p = .15 (noise) (wisdom_lag.py).
- 584 Cicada passphrases × OpenSSL EVP md5/sha1/sha256 × 3DES/DES/Blowfish/CAST5/AES/RC4 × modes — 49,056
  decryptions (wisdom_crack.py).
- NEW: 154 passphrases from the boot-image metadata (the mtimes above in Unix and clock form, sizes, ISO MD5,
  message.txt text, file names) — 12,936 decryptions, 0 hits (`wisdom_crack_mtime.py`).
- NEW: the LP2 p49–51 256-byte block as key, 3,006 constructions, 0 hits (machine/block_vs_wisdom.py).

## What it probably is (plausible / speculative)
- Plausible: ciphertext from a symmetric cipher with an unknown key, made on 3 Jan 2013 right before release.
- Speculative: decoy. Nothing points to it, it sits in /tmp, and the two names are a moral pair
  (Blake: "the road of excess leads to the palace of wisdom… if the fool would persist in his folly he would become wise").
  Two identical copies named as opposites could itself be the message.

## What the Unix times turn into (`unix_dates.py`) — 12 Dec
All UTC; US Eastern = UTC−5. wisdom 1357176222 = Thu 3 Jan 2013 01:23:42 UTC (Wed 2 Jan 20:23:42 New York);
folly 1357176310 = 01:25:10 UTC. Signed message: signature 00:08:11, file written 00:08:46 (35 s later), plain
message.txt 00:08:57. message → wisdom 4,485 s (1 h 15 m); wisdom → folly 88 s.
Factorisations: wisdom = 2·3⁴·109·151·509 (109 = last Gematria prime, 509 appears in the 503·509·3301 "key-name"
product) — speculative coincidence: 8 numbers × many "interesting" primes makes such hits expected.
Others: folly 2·5·7·19388233; prime_echo 11·43·2868557; cicada launcher 2³·7·13²·193·743; message.txt.asc
2·2311·293633. None prime. Base 29 (Cicada's 0–9A–S): wisdom 284P1O2, folly 284P1R3.
As seeds (32 generators, mod 29/30, report's cipher form, 55 targets): best single z 5.08 (Spirals start,
sha512 bytes, seed = message.txt mtime) but it fades to z 1.6 over the full section (a real key would grow);
best mean 0.958 vs random max 0.938. NEGATIVE. As wisdom passphrases: 12,936 decryptions, NEGATIVE.
