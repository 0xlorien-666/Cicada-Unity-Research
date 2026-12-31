# R94 — What the archive preserves and what Emerson explains

31 December 2026 · [Checkpoint](../START_HERE.md) · [Ledger](../RESEARCH_LEDGER.md)

**Result.** All 58 working JPEGs match an archive commit dated May 11, 2014. This dates the evidence for the production features to that archive. The original authoring application, editable document and alleged working PDFs remain unidentified. The literary comparison below is interpretive. No new plaintext is claimed.

## Publication history

The [2014 commit](https://github.com/micheloosterhof/cicada-2014/commit/6c3421a4d245596e403c88e037509d162a2afd17) records 60 files in the change. The release directory has 0.jpg through 57.jpg and an HTML index referencing all 58. A separate message sits outside it. No PDF appears in that change. For each filename, the archived Git blob ID matched the corresponding working file and the [R82 inventory](r82_inputs.txt). A mirror's commit date cannot establish everything the server hosted. Copies of the same bytes count as one source for the artwork.

The [2016 collection](https://github.com/mortlach/idkfa/commit/8764c5bf8f1e805c48c3513cba9c0dedf526a666) lists two ZIPs and a transcription. Its filenames alone do not resolve the contents of either ZIP. A [later PDF collection](https://github.com/pnotisdev/cicada3301/blob/main/docs/SOURCES.md) explicitly describes printing 75 images to PDF.

The [Trujillo interview](https://therealsamizdat.com/2019/08/30/cicada-files-ghost3301-interview/) was recorded August 19, 2019. Its publication note says September 2. At 24:37 the speaker recalls seeing about 37 pages across an unspecified number of PDFs. That does not establish a single 37-page manuscript, its date or full length. [Subsequent correspondence](https://therealsamizdat.com/2019/10/24/cicada-files-marcus-wanners-halfassed-journalism/) disputes the speaker's credentials. No independently dated draft or second witness was verified.

## Production evidence

All 58 files are 2400 × 3600 pixels at a nominal 400 dpi, equivalent to 6 × 9 inches. The 35 RGB and 23 single-channel JPEGs all carry the same 2,576-byte Artifex RGB profile. Its SHA-256 is `942e0f66212eb8ad252706559da5007d893d7350652704f8d115d5e6074479d0`. The profile matches Ghostscript 9.10, [9.14](https://github.com/ArtifexSoftware/ghostpdl/blob/ghostscript-9.14/gs/iccprofiles/default_rgb.icc) and 9.19. Multiple matches preclude version attribution. The [9.14 JPEG writer](https://github.com/ArtifexSoftware/ghostpdl/blob/ghostscript-9.14/gs/devices/gdevjpeg.c#L444-L451) checks component counts before attaching a profile. Retention of RGB metadata on grayscale output is consistent with a later conversion.

**Synthetic control.** Rendered a separate 432 × 648 point PostScript document at 400 dpi using Ghostscript 10.05.1, tiff24nc and the historical profile. With Pillow, selected grayscale when the RGB planes agreed everywhere, otherwise RGB. Preserved density and profile and exported with JPEG quality 92, optimization enabled and default sampling. Both fixed header layouts matched, excluding image-dependent Huffman tables and scan data. Direct JPEG output under the settings tested gave different tables. Faint colour on 4 or 841 source pixels independently produced RGB files with entirely neutral decoded pixels, as on page 1. Matching selected settings demonstrates feasibility. It cannot identify TIFF, PDF, PostScript or any particular software as the historical workflow.

**Correction to colour counts.** Counts of pixels with unequal RGB components depend on decoder settings. The following comparisons used Pillow RGB and FFmpeg rgb24 on the same original JPEG regions. Each number is per page. Left strips are the first 550 columns, header and footer strips the first or last 600 rows.

| Region | Pillow | FFmpeg |
|---|---:|---:|
| 3 left | 0 | 0 |
| 4–7 left | 43 | 64 |
| 8 left | 1,189 | 1,184 |
| 10, 12, 14 left | 1,462 | 1,460 |
| 33 footer | 406 | 411 |
| 34–39 header | 759 | 781 |

All six header strips matched pixel for pixel within the same decoder. Page 33 has a closely similar footer with small rendering differences. The one-plus-six layout establishes a recurring ornament. It does not establish an intended cube. See [R82](2026-12-21-r82-visual-story.md) for the broader inventory, R62–63 for border widths and [R72](2026-12-20-r72-tree-grid.md) for local illustration sampling. Nominal page density and effective artwork resolution measure different things.

## Literary comparison

The [2014 trail](https://github.com/scream314/cicada3301/blob/master/2014.md) identifies Emerson's [Self-Reliance](https://math.dartmouth.edu/~doyle/docs/self/self.pdf). The surviving clue alludes to the essay without naming it. Pages 9–10 ask what self deserves trust. Pages 17–18 distinguish physical travel from the mind's imitation of others. This makes a useful comparison with the inward pilgrimage and the two dialogues in [LP1](https://github.com/krisyotam/cicada3301/blob/main/liber-primus/decoded/DECODED-PAGES.md).

In [Essays, First Series](https://www.gutenberg.org/files/2944/2944-h/2944-h.htm), Compensation places the whole in each part, The Over-Soul describes shared being, and Circles treats a settled understanding as a boundary one can outgrow. [The American Scholar](https://emersoncentral.com/ebook/The-American-Scholar.pdf) supplies the drop and ocean image. These parallels do not demonstrate deliberate references to those additional works.

**Counterevidence.** The welcome already uses a collective voice before either dialogue. The second dialogue's plural ending and the [final parable](https://www.cicadasolvers.com/wiki/liber-primus/lp2/57-jpg/) therefore cannot establish a linear progression from individual to collective identity. “I am → we are” is a reader's synthesis. The tension between independent judgment and shared experience remains open. See R76, R90–93. The earlier audio already contains the imperative *emerge*.

Revisit source attribution with a dated working document, a contemporary production account, or independent evidence naming another essay. Re-rendering the same images or repeating the interview adds no independent witness.
