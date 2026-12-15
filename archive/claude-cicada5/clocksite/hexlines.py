"""Hex grid from the fan site image assets/gallery/cipher-lines-rainboic.webp (transcribed by eye; 11 lines)."""
L="""46 29 4d 40 4e 63 52 66 55 6d 58 6a 32 72 35 75 38 78 2f
41 3f 44 48 47 2d 4b 61 50 64 53 67 56 6b 59 70 38 73 36
76 39 79 24 42 26 45 29 48 40 4d 62 51 65 54 68 57 6d 50
71 34 74 37 77 21 2d 2d 2d 2d 2d 2d 38 79 2f 42 3f 45 28
48 29 4d 62 51 65 53 68 56 6d 59 71 33 74 36 77 39 7a 24
43 26 46 29 4a 40 4e 63 52 66 55 6a 57 6e 56 72 34 75 37
28 2f 41 25 44 2a 47 2d 4b 61 50 64 53 67 56 6b 59 70 32
73 35 76 38 79 2f 2d 2d 2d 2d 2d 2d 2d 24 43 26 45 29 48
40 4d 63 51 66 54 6d 57 6e 50 72 34 75 37 78 21 41 25 44
2a 47 2d 4a 61 4e 64 52 67 55 6b 58 70 32 78 35 76 38 79
2f 42 3f 45 28 48 2b 4d 62 50 65 53 68 56 6d 59 76 33 34 4a""".splitlines()
for i,l in enumerate(L,1): print(f'{i:2d}',bytes(int(x,16) for x in l.split()).decode('latin1'))
