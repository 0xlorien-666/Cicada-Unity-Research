# Fan site "Cicada Clock" (cicada-handdrawn-clock.xxmattdwarrenxx.chatgpt.site) — checked 11 Dec 2026

Downloaded: index.html, all JS/CSS, service worker, manifest, every image (videos skipped from the bundle).
Copy in `site/`. The /api/visits endpoint was NOT called (it would change the visit counter).

## What the code does (documented, read in full)
- rune-clock.js: standard Gematria Primus table (2…109). Clock hand angles → nearest hand-drawn number on the
  face → shows the rune whose prime value equals that number. No cipher, no hidden data.
- hand-numbers.js: hand-measured (x,y) positions of the numbers drawn on face.png (bands 1–40, 41–60, 1–20, hours).
- sw.js: offline cache list only. chain.js / gps.js / field.js: demo blockchain, GPS, notes.

## Images
- face.png: hand-drawn cicada on cork, clock numerals plus several number rings. Personal artwork.
- cipher-lines-rainboic.webp: 11 lines of hex with "±1 difference" notes. Decoded as ASCII (`hexlines.py`):
  "F)M@NcRfUmXj2r5u8x/", "A?DHG-KaPdSgVkYp8s6", "v9y$B&E)H@MbQeThWmP" … Letters step by 3 through the
  alphabet (A D G K P S V Y / a d g k p s v y) with interleaved digits and symbols: the look of a generated
  "encryption key" pattern string; the ±1 differences are variants of the same pattern.
  No match anywhere in the Cicada archives we hold (2012–2017 signed messages, LP transcriptions).
- vesica-pgp-rainboic.webp: a PGP public-key block. Decoded the first lines: Ed25519 key (algorithm 22)
  created 2026-12-10 00:24:03 UTC, user ID "Cicada Clock Visit Signer", made with Sequoia-PGP.
  → The site's own key from yesterday, NOT Cicada's (Cicada's messages are signed with key ID 7A35090F).
- gematria-primus-rainboic.webp: hand-drawn alphabet chart numbered 1–59, not the Gematria Primus prime values.
- equation-*.jpg, rainboic-manuscript.webp, vesica images: AI-style art (pseudo-script, decorative formulas).

## Verdict: nothing here bears on the Liber Primus. (documented)
