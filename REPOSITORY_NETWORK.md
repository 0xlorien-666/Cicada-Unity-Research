# Repository network — checked 2026-12-14 UTC
Unity coordinates research; upstreams remain independent. Both owned forks matched their upstream default-branch heads exactly at verification.

| Owned fork | Upstream | Branch | Verified commit |
|---|---|---|---|
| [cicada3301](https://github.com/0xlorien-666/cicada3301) | [Dukotah](https://github.com/Dukotah/cicada3301) | master | a571a66f7c69035b59aedd2cab8c1b2f9d61f94d |
| [liberprimusanalysis](https://github.com/0xlorien-666/liberprimusanalysis) | [Leo-Y-Zhang](https://github.com/Leo-Y-Zhang/LiberPrimusAnalysis) | main | 0b907164e95e3a44ee74c1d28efbf4688b770865 |
| — | [yo-yo-yo-jbo/cicada_tools](https://github.com/yo-yo-yo-jbo/cicada_tools) | main | 717625c5c742a706149a4aedd4e5e7d4d92fdd71 |
| — | [krisyotam/cicada3301](https://github.com/krisyotam/cicada3301) | main | ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d |

Pinned references, not submodules or continuous synchronization. The connector cannot enumerate all upstream forks; both owned forks were verified individually. Do not write to upstreams.

## Current research
- [Dukotah current handoff](https://github.com/Dukotah/cicada3301/blob/a571a66f7c69035b59aedd2cab8c1b2f9d61f94d/liber-primus/PICKUP-HERE.md): Round 49, shared-keystream tests negative, order-free recognizer under output-side key-skip negative for tested families; hidden/deletion channels not excluded.
- [Leo analysis](https://github.com/Leo-Y-Zhang/LiberPrimusAnalysis/blob/0b907164e95e3a44ee74c1d28efbf4688b770865/README.md): 86 adjacent repeats in 12,956 unsolved runes vs ~447 expected under independence; cipher not uniquely identified.
- Freeze geometry, operator and validation protocol before testing; preserve anti-repeat dependency and physical boundaries in controls. No new LP2 plaintext verified.

## Fork visibility recheck — 2026-12-14 18:43 UTC
User reports adding more forks. Owner-affiliation, owner-filtered and installation-scoped listings each still expose only the two known Cicada research forks plus Unity and seven unrelated repositories; no additional research fork names surfaced. Installation reports all-repository selection. Direct user-repository REST list blocked by connector. No additional forks integrated or modified in this pass. Recheck or use explicit repository URLs before updating pinned network.

## 2026-12-15 integration update
Two additional owned forks are now visible and pinned: [liberprayground](https://github.com/0xlorien-666/liberprayground) (upstream relikd/LiberPrayground, main, 719380ebee0523ad7f2fbf389c6f960d51bea5a4) and [cicada-library](https://github.com/0xlorien-666/cicada-library) (upstream cicada-solvers/cicada-library, master, 897459424d89c49ba3438ff015e705a2204f0586). Earlier two owned fork heads unchanged. No new upstream-head check. The four repositories are referenced rather than merged; preserve original authorship and licenses. See [integration audit](research/2026-12-15-community-integration-audit.md) for all 13,136 LP2 rune agreements, 86 repeats, 2,979/2,979 known-solution control, LP1 and punctuation discrepancies, and [offline verification script](scripts/verify_community_sources.py) (equivalent JS audit run; Python script not yet executed). Dukotah ledger has443 entries; use coverage and positive-control fields, not unqualified exclusions. No new plaintext.

## 2026-12-15 evening upstream check (Claude, git ls-remote / shallow clone)
Dukotah/cicada3301 upstream moved to 5b0f9b6f42799f01b8d142b7f66fc6a89e676b38 (2026-12-14, merge PR39: V-SILENT/V-DELETE/V-TWOLAYER decoders, Lean lp2 formal core); owned fork 0xlorien-666/cicada3301 still at a571a66 (behind upstream; not synced — owner decision). Leo-Y-Zhang 0b90716, yo-yo-yo-jbo 717625c, krisyotam ccb069b, njloof 6acd3bb, relikd/LiberPrayground 719380e, cicada-solvers/cicada-library 8974594: unchanged from pins.
