---
name: unity-archive
description: Reconcile original research files, nested savepoints and Git objects; preserve exact bytes and provenance without duplicating research.
---
# Archive workflow
Read ../../archive/COMPLETENESS_AUDIT.md and ../../archive/NESTED_RECONCILIATION.md. Use the original ZIPs and exact paths from ../../archive/NESTED_INVENTORY.tsv. Distinguish filename candidates from verified content matches. An original SHA-256 is not the same as a Git blob object ID.
Use ../../scripts/archive_reconcile.py with a local clone and explicit archive paths. It inventories nested members without executing or extracting arbitrary paths. It supports SHA-1 and SHA-256 Git object formats. Default operation is read-only. Review absent members for provenance and permissions; create an explicit allowlist of hashes before copying any selected files. Preserve versions, do not silently overwrite, keep original archive paths in the manifest, and use normal reviewed Git commits. Never upload third-party scans or unrelated personal material indiscriminately.
After import, re-run reconciliation against the committed tree; store inventory/checkpoint with exact coverage. Do not claim the inaccessible chat history is complete.
