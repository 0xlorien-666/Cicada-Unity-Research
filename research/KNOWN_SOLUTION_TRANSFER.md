# Known-solution transfer protocol (R17/R18/R03)
Checkpoint 2026-12-14. No new LP2 plaintext. Separate established solved examples from proposed matrix words.

## Source and control catalog
- Leo-Y-Zhang, pinned 0b907164e95e3a44ee74c1d28efbf4688b770865: verify_solved.py (blob 859d475ab70360efd4c7634d681f81fd703a8ad4), build_dataset.py, lp.py. Nine known section controls; verify_solved checks known prefixes, not independent validation of every character.
- Dukotah data and page mapping; dataset blob 0c759f6abd2f875a55994fd3f7148215074729e6. Use physical page IDs from data/LP2_PAGE_MAP.csv; dataset legacy page field shifts after p50.
- Known families: direct transliteration (Wisdom, Loss of Divinity, Instruction, p57); Atbash (Warning); Atbash then index +3 mod29 (first Koan; sign convention explicitly stated); Vigenere subtraction with DIVINITY and selective F skips (Welcome), FIRFUMFERENFE and selected skips (second Koan); p56 subtract phi(p_t)=p_t-1, skip 4th F occurrence without advancing key clock. Do not assume one universal operator.
- F policy is occurrence-specific, not every F. Upstream Welcome counts differ with corpus scope; reconcile before comparison. Use rune indices for modular arithmetic, GP for prime arithmetic.
- Fresh minimal local reproduction on legacy segments55/56 (physical56/57): {"source":"0c759f6abd2f875a55994fd3f7148215074729e6","p56Length":85,"p57Length":95,"Fpositions0":[35,47,51,56,74],"skip0":56,"knownTitleMatch":true,"roundtripMatches":85,"wrongClockDifferentPositions":29,"p57identityTitleMatch":true}. Title match and roundtrip are sanity checks only; inverse is algebraically guaranteed and not a new solve. No full decoded text stored here.

## Transfer design
1. Build structured records from known sections: raw glyph position, physical page/line/word, F occurrence and clock state, expected output index and applied modular offset. Preserve raw vs normalized representations.
2. Separately record image-only features: artwork, boundary, direction, numeric registers, red marks, dots. Do not derive features from plaintext labels when testing prediction.
3. Compare operation family and clock policy across solved examples. Leave one entire known section out before testing classifier or schedule. Require correct operation, direction, phase, skip locations and output on held-out data. Report class imbalance, alternatives and baselines; nine sections is small.
4. Only transfer a rule to unsolved target once frozen and positive controls pass. Compare with existing external negative ledger; no generic key sweeps or repeated doublet recount.
5. Other researcher's proposed matrix outputs MIND, AND, CAN, THE, WEAK, THAT, REAP remain unverified. Request/recover exact source page, rune coordinates, prime/phi/lookup arithmetic, full selection family and negative controls before registering as solved. Test exact location and full output on untouched target; common short words alone are weak evidence. No word inserted as a crib without labeling it.
6. Recover R03 original constraint ledger rather than relying on constructed projections. Archive exact evidence and failed variants.
