# R84 · Blake's cover illustrations and the 1805 printing session

21 December 2026 · [Ledger](../RESEARCH_LEDGER.md) · Art historical provenance and image comparison

## New finding

Joseph Viscomi's [Signing Large Color Prints](https://viscomi.sites.oasis.unc.edu/viscomi/Blakes_Signature/index.pdf), Tables 3 and 5, pp. 377, 380, identifies a discrete later printing group of three Blake monotypes. The two Tate works were also recorded among Thomas Butts's purchases on **7 September 1805**.

| Work | Butlin catalogue | Collection | Proposed date and impression |
|---|---:|---|---|
| Nebuchadnezzar | 301 | Tate | ca. 1805, first impression of that printing |
| Nebuchadnezzar | 303 | Minneapolis | ca. 1805, second impression of that printing |
| Newton | 306 | Tate | ca. 1805, separate impression |

The Tate sheets have 1804 watermarks even though the signatures carry 1795. Boston Nebuchadnezzar (302) and Philadelphia Newton (307) are assigned to the earlier 1795 printing in Viscomi's Table 1. This is a specific production-history connection, beyond the general literary pairing recorded in R83. Both Tate works appearing together in the same museum exhibition is also documented in the [Met's 2001 online gallery](https://www.metmuseum.org/exhibitions/listings/2001/william-blake/photo-gallery).

## Image evidence

Two separate public historical archive copies of the cover (scream314/cicada3301 and micheloosterhof/cicada-2014) yielded the same 1327 × 1427 JPEG, Git blob 90d04bc54e9a35e3171a92386b5932a2dfb8e98f, content SHA-256 15b2b99fe15ff34ef3eab574bb84bfaad0a119674be2ca5baf65951e6a9bd865. This verifies consistency between those two archives, not independence of their underlying photograph or the original distribution.

Reference images obtained from the Met gallery and [MIA's archived educational site](https://artsmia.github.io/ancient-pages/0/mythology/slide15.html).

| Reference | Native raster dimensions | SHA-256 |
|---|---|---|
| Minneapolis Nebuchadnezzar | 240 × 171 | 261766be776fe2373a2070eec0e0a13b65d6d221030de4ffe2be2ab8f12db89e |
| Tate Nebuchadnezzar | 500 × 352 | b36ee91251e3c07224ef733de59fa8727fa81a0240a56e23b3a496c67d9d9b47 |
| Tate Newton | 500 × 388 | c3319604d65bc387c2b34a089faaca6a493d5ea4ee91d3cc31d4352d40e4f2e9 |
| Whitworth Ancient of Days, ca. 1824 | 300 × 414 | fc6a891f771e0b71712670e31913454476b33d52bd689cae5e8ae5e8e90974d4 |

The grayscale image comparison excludes panel seams. It scans eight orientations (four quarter-turns with and without horizontal reflection), 50 equally spaced scales from 12% to 100% of fit extent, and all integer translations in each reference thumbnail (longer dimension capped at 300 px). Score is normalized correlation over each candidate window. The initial 35–100% range was too restrictive for the small hand crops. These are descriptive maxima of an exploratory search, not significance tests, and small windows can produce high spurious scores. For this art-attribution audit the alternative artworks act as specificity controls. No blind held-out target or independent source-photo reproduction test was performed.

| Panel | Minneapolis | Tate Nebuchadnezzar | Tate Newton | Whitworth Ancient |
|---|---:|---:|---:|---:|
| Left | .7320 | **.9169** | .7941 | .7789 |
| Right | .6666 | .7299 | .7216 | .7081 |
| Upper center | .7500 | .7351 | **.9748** | .7163 |
| Lower center | .8529 | .8633 | .8955 | .9014 |

The left panel visually matches the fingers, wrist, beard and adjacent surface in the Tate Nebuchadnezzar, with color differences between the two reproductions. The Newton panel visually matches the hand holding the compass, the other pointing hand, and the drawn diagram in the Tate Newton. The exact Tate-derived image files and reproduction settings are unproven. The right-hand source impression is unresolved. The lower panel is identifiable as Ancient of Days at subject level, but the particular Whitworth edition differs in color and the correlation optimum is a very small patch. The Boston image and other independently dated high-resolution impressions were not obtainable in this pass. Do not interpret the numerical maxima as proof of the right or lower panel's precise edition.

## Documentary trail and significance

The [William Blake Archive announcement of 7 March 2012](https://blog.blakearchive.org/2012/03/07/publication-announcement/) documents the expansion of digital editions of the large color prints. The [2 December 2012 update](https://blog.blakearchive.org/2012/12/02/publication-announcement-2/) records completion of the catalogue of traced impressions. Both predate the 2014 manuscript. Their historical availability is established; the identity of the digital files used for the collage is not. Boston reference: [AMICA catalogue 27.354](https://luna.davidrumsey.com/amico167075-16511.html). The [Commons Boston file history](https://commons.wikimedia.org/wiki/File:William_Blake_-_Nebuchadnezzar_(MFA_Boston).jpg) lists a 2008 archive-derived reproduction and a 2013 MFA-derived reproduction. Those records do not themselves establish that either image was used.

The four collage panels omit all the figures' faces and emphasize hands and their activity. This visual editorial choice is directly observable. The Met explains Newton and Nebuchadnezzar as complementary images of restricted perception, reason and sensation respectively. This makes the pair's shared artistic and production history relevant to the literary reading from R83; it does not establish a unique authorial message. The 1805 three-impression group would be an especially interesting provenance connection if the right panel were independently attributable to the Minneapolis print, but our evidence does not support that claim yet.

No cipher test or new plaintext. R83's earlier documented Daniel and Milton connections remain unchanged. All quantitative scores concern art-image similarity only.
