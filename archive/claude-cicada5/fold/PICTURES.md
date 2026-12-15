# LP2 pictures: what they show and what was tested (7 Dec 2026)

Source: the 58 page scans (pages 0–57) in the uploaded `cicada_tools-main.zip`. Contact sheets were made of every page, and the drawings were cropped and measured.

## Finding 1: the five dots are one figure shown in flipped positions (`dots.py`, `five_dots_flips.png`)
Pages 7, 23 and 56 each have a group of exactly **five** dots. I measured their centres to the pixel.
- **Page 23 is page 7 flipped top↔bottom.** The x values are identical, and y on page 23 = 3675 − y on page 7, within 3 px for all five dots.
- **Page 56 is page 7 flipped left↔right.** x on page 56 = 2402 − x on page 7, and the whole figure sits 419 px higher.
- **Page 23 to page 56 is therefore a 180° turn.**
- **Documented:** this is deliberate. Random five-point sets come nowhere near a match this close.

Taken together, the three copies show identity, a top-bottom flip, a left-right flip and, by combining those, a half-turn. That is the four-state Klein-group idea from your ELIAPE PDF, drawn into the book by Cicada itself. It's also a real five tied to pictures rather than arithmetic.

- **Page 7** is the last page of the "spirals" section.
- **Page 23** is the first page of the "mayfly" section.
- **Page 56** is the solved "an end" page with the deep-web hash. So the dots sit at section boundaries.

## Finding 2: mirroring recurs throughout the artwork (by eye; not measured)
- **Pages 8–14:** the branch tree switches sides on every page (left, right, left, …), a left-right flip from page to page.
- **Pages 24–26:** the mayfly figures are mirrored both top-bottom and left-right, so each page carries all four states at once.
- **Crosses:** they stand upright on pages 0–2 and lie on their side on page 22, above a lying body. That is a 90° turn.
- **Cicadas:** pages 53 and 55 reuse the same cicada drawing without flipping it.
- **Trees:** page 32 has a blurred tree and page 55 a faint outline tree. My automatic shape match was **inconclusive**, so I make no claim either way.

## Finding 3: the cuneiform header (pages 33–39)
- The same two-line group of cuneiform signs is repeated on every page of the section, and twice on page 33 (top and bottom).
- Some strokes look like Babylonian number wedges (the 10-hook and the 1-wedge). Others are full signs, not numbers.
- **Speculative:** I can't read cuneiform reliably. A reading from someone who knows cuneiform, or from your Enuma Elish sources, would settle what it says.
- The section's paragraphs are numbered in red, 1 to 5, across pages 36–38: another five that comes from the layout, not from the cipher.

## Tests of "the picture is the instruction"
| idea taken from the pictures | test | result |
|---|---|---|
| Lay page 7 over 23 and 56 using the flips the dots show | `dots_overlay.py`: overlay the runes with those flips, both signs, and measure IoC | 0.84–1.13, which is noise (English ≈ 1.88) |
| Each page must be *read* flipped before decrypting | `flipped_reading.py`: every unsolved page, read in all 3 flipped orders, against 890 key streams and 18,835 word keys, in 4 decrypt modes | no hits. Best window −6.22, which is noise (the known solves score −5.5) |

## Where this leaves the "how to solve" idea
- **Documented:** the book deliberately teaches flipping and turning, using a five-dot figure, at section boundaries, ending on the solved page.
- **Documented:** flipping the reading order or overlaying pages and then running ordinary key streams does not produce English.
- **Plausible:** the flips act on something other than the reading order of the runes. Candidates:
  1. the 29-rune alphabet (writing the Gematria table as a grid and flipping it gives a new substitution alphabet);
  2. the key rather than the text (for example reversing the totient stream);
  3. the hidden data layers inside the image files.
- **Next, cheapest first:**
  - Turn the Gematria table into flipped and turned grids (5 rows suggest a 5×6 layout), and test each resulting alphabet with the existing battery.
  - Check whether the pages that carry dots or crosses share anything in the image-file data layers.
