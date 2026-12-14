# R06 frozen transfer to the Spirals 308 interval / 2026-12-15 / Claude (chat workspace)
Prior ledger IDs: R06 (Hollow core 13/64), R16, R14 (no universal transfer). Archive checked: hollow_boundary_frontier (Wing lag-88 windows), hollow_next_audit (raw lag scan, recurrence), spirals_hollow_reflection (14x22 reflection between the same two 308 blocks).
New evidence (why not duplicate): (1) a global look-elsewhere for the Hollow core statistic over ALL rectangular layouts × ring depths × displacements × multipliers had not been run; (2) the exact frozen core rule had not been applied to the Spirals 308 black-rune interval (the reflection test used a different statistic).
Source: yo-yo-yo-jbo/cicada_tools section JSON (pinned 717625c), loaded by archive/claude-cicada5/ledger/lp.py. LP2 filenames 6, 7, 54, 55; zero-based stream positions within each 308 unit; F counted as rune 0.
Hypothesis and prediction BEFORE target inspection: if the Hollow core relation is a module rule, the 308 black runes between the p6 red block (11) and the p7 red block (14) — the handoff's "equal payload" partner — show K well above chance. Success fixed in advance: one-sided p < 0.01.
Operator: reshape 14×22 row-major, core rows 3–10 × cols 3–18 (128), earlier = first 64 core cells, later = last 64 (stream lag 88); K = #{later ≡ 14·earlier (mod 29), earlier ≠ 0}. No retuning.
Search size: 1 frozen test (primary). Look-elsewhere audit on Hollow: 36 layouts (all r×c = 308, both orientations, every ring depth with core ≥ 48) × all displacements × multipliers 1–28.
Controls/null: 100,000 composition-preserving shuffles of the target; Hollow itself reproduces K = 13 (calibration, not a test); 2,000 shuffled Hollows for the global audit.
Command: archive/claude-cicada5/r06/r06_frozen_transfer.py; archive/claude-cicada5/h1214/hollow_global.py (paths need editing).

Actual numeric outputs
- Target located exactly: 114 runes on p6 + 194 on p7 = 308 (assertion passed). Red blocks 11 (p6) and 14 (p7).
- PRIMARY: K = 3, null mean 2.25, P(null ≥ 3) = 0.393. Without the F filter identical (0.392). → NEGATIVE.
- Exploratory: all 12,341 sliding 308-windows of p0–53: mean K 2.31 (shuffled 2.12), max 9 (shuffled max 9), no window ≥ 13.
- Stream-wide lag-88 ×14 (p0–53): 449 / 12,109 vs 417.6 expected (z 1.54), rank 3 of 28 multipliers — nothing.
- Hollow global audit: the real Hollow's best cell over all 36 layouts IS 14×22 / 3 rings / d 88 / ×14 (13/64, binomial p 2.45e-7); 2,000 shuffled Hollows reach that in 1.1 % → global p ≈ 0.011 for this family.

Verdict and limitations: the Hollow core relation survives a family-wide correction (p ≈ 0.01, lower bound because earlier Hollow searches were broader than this family) but does NOT transfer to the pre-registered partner block, nor to any 308 window of p0–53. Treat it as a Hollow-local feature.
What is not covered: other partitions of the core (column-major halves, interleaved), multipliers other than 14 on the target (deliberately not searched), non-rectangular physical layouts.
Reopen condition: an artifact-derived reason to expect the rule in a specific other unit, fixed before inspection.
Next concrete task: R17 physical layout — check whether the 14×22 shape or the 88 offset has any physical counterpart on p54–55 (line lengths, image regions) before more statistics.
