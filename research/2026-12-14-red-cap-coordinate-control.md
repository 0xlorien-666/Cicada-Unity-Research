# R17/R24 — oversized red cap coordinate cross-check and positional control
2026-12-14 UTC. No new verified plaintext. Historical inventory sources: archive/library/red_rune_grid_audit.py, red_rune_grid_results.txt, red_rune_followup_results.txt, red_stream_clock_results.txt, red_cap_pentagon_audit_results.txt, red_column_selector_results.txt, red_station_results.txt, red_equal_payload_results.txt. Distinguish 25 oversized caps (10 LP1 internal rune-bearing plates, 13 unsolved LP2, 2 solved LP2), 16 unsolved LP2 red passages (213 runes), and other red markings. Historical red cap sum GP1440, 1-based index sum409, 0x409=1033; zero-based index sum384. Conditional historical combinatorial count 10588/24504480 selections share both totals, not a corrected probability of design. Grid arrangement is constructed; prior fixed seed and overlay tests do not establish cipher. The graphic subtraction/Algiz overlay recollection is not independently recovered as a pixel mask here.
## Fresh source cross-check
Pinned krisyotam/cicada3301 commit ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d, liber-primus/runes-text.txt blob 43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Correct physical page map (empty p50), alphabet as in scripts/totient_fibers.py. Compare historical cap rune and page-local 1-based offset against independent repository transcription (not necessarily independent lineage, no visual verification). All 15 LP2 glyphs match exact positions. Table:
| physical page | local1 | glyph | global0 |
|---:|---:|---|---:|
|0|1|ᛋ|0|
|3|1|ᛚ|729|
|3|120|ᛈ|848|
|6|72|ᚪ|1541|
|8|1|ᛉ|1874|
|15|10|ᛚ|3612|
|23|1|ᚢ|5506|
|27|1|ᛗ|6527|
|33|1|ᛞ|7960|
|33|92|ᛝ|8051|
|39|120|ᛡ|9519|
|40|1|ᚠ|9640|
|54|1|ᚪ|12648|
|56|1|ᚫ|12956|
|57|1|ᛈ|13041|
## Fresh R24 positive-control gate
Hypothesis: literal raw cap index equals W=sum(j*r_j) mod29 for the seven immediately following plaintext runes, j=1..7, zero-based GP indices. One fixed rule, no retuning. Reuse p56 prime-minus-one decrypt, fourth ciphertext F skip without advancing clock; p57 direct. p56 raw cap25, decoded cap24, following indices [9,18,9,23,7,10,2], W12. p57 raw/decoded cap13, following indices [24,4,24,17,20,18,20], W27. 0/2 raw-cap matches (decoded also fails). No unsolved target tested. This specific universal immediate checksum fails, not a general rejection of red caps as ordered selectors or module-specific metadata.
## Next
Independently inspect original raster glyph sizes and stroke masks, especially p8 Algiz, and preserve source-image hashes, crop coordinates, physical transforms, and overlaps. Separate actual red glyph from red passage and decorative border; register fold with non-target landmarks before measuring overlaps. No geometric operation selected from desired output. LP1 internal plate numbering must not be silently treated as unified image numbering. No raw image inspected in this pass.

## Base notation reminder (user emphasis)
Prior red_base_centres, red_sexagesimal, timestamp_red_clock results recovered. Keep conversion (same integer) distinct from reinterpretation (same digit string). Fresh arithmetic: GP total 1440 = 0o2640 = 0x5A0; 1-based sum 409 = 0o631 = 0x199; zero-based sum 384 = 0o600 = 0x180. Reinterpret decimal glyph string 409 as hex gives 1033 = 0o2011 = 0x409; reinterpret glyph string 3301 as octal gives 1729 = 0x6C1, not decimal 3301 (0o6345 = 0xCE5). 91+809=900=0x384, while decimal 384 is 0x180. These are deterministic arithmetic and already-related historical leads, not independent cipher evidence. Prior red_base_centres magic polynomial gcd b−10 for each original square (base reinterpretation preserves exact magic property only at base10 among valid integer bases). Prior base60 red keystream heldout p=.809919; timestamp selected phase beaten or tied by 21/60 phases. No broad base sweep or new plaintext claim. Before future base test freeze digit source, source base, destination base, index origin, and whether operation is conversion or reinterpretation.
