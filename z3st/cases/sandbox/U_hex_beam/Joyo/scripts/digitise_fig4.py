#!/usr/bin/env python3
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Joyo S8-S10: digitise the measured profiles of Fig. 4 (Ohgama et al. 2025)
# Version: 0.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Reads D(z) of the measurements (black squares, EXP) of S8, S9 and S10 from the raster image of Fig. 4 and
prints, for the 10 stations z = 570 ... 2370 mm (from the core support plate), the value D in mm and a flag.
S10 is also compared with its known profile (IWGFR EX-1B), as a check of the method.

Not a plot digitiser: a script written for this figure with numpy and Pillow (z3st conda env).

Image. Fig. 4 is a raster image of 1211 x 774 px inside the PDF (no vector data), stored as a CMYK JPEG
(PDF page 3, xref 32). Extract it, converting to RGB, with PyMuPDF (not installed in the z3st env):

    python -c "import pymupdf; d = pymupdf.open('2025_JoyoExperimentalData_Bowing_Ohgama.pdf'); pymupdf.Pixmap(pymupdf.csRGB, pymupdf.Pixmap(d, 32)).save('fig4_native.png')"

Run:    python digitise_fig4.py fig4_native.png

Calibration, on the grid lines of the figure:
    D = 0 at the pixel column x0 = 277.0 (S8), 618.0 (S9), 953.5 (S10);   11.3 px per mm of D (56.5 px per 5 mm);
    z linear in the pixel row: y = 32.5 + (2500 - z) 586 / 3500   (z in mm from the core support plate).

Rule. The black squares (EXP, 1.06 mm wide) are drawn under the coloured markers of the codes:
    black visible on one side of the markers: the visible edge +- HW (half width, 0.53 mm) gives the centre;
    black visible on both sides: the middle of the black extent;
    black hidden by the markers: centroid of the markers, a proxy and NOT an experimental value.
Checked on S10: edge errors 0.01-0.07 mm typical (max 0.27 mm), proxy up to 0.6 mm.
The top station is replaced by Dmax of Table 4 in data/joyo_S8_S10_profiles.csv.
"""
import sys
import numpy as np
from PIL import Image

im = np.array(Image.open(sys.argv[1]).convert("RGB")).astype(int)
mx, mn = im.max(axis=2), im.min(axis=2)
black = (mx < 75) & ((mx - mn) < 30)
colour = (mx - mn) > 70                         # red / blue / green markers of the codes
x0 = {"S8": 277.0, "S9": 618.0, "S10": 953.5}; ppm = 11.3
y = lambda z: 32.5 + (2500 - z)*586/3500
st = [570 + 200*k for k in range(10)]
known = [0, 0.2, 0.4, 1.0, 1.6, 3.2, 5.4, 7.2, 10.8, 13.5]       # S10 = EX-1B
HW = 0.53                                                       # half width of the EXP square [mm] (S8 z=570 fully visible)

def extent(mask, k, z, dmax):
    l = int(x0[k] - 1*ppm); r = int(x0[k] + dmax*ppm)
    y0 = int(round(y(z)))
    ys, xs = np.nonzero(mask[y0-5:y0+6, l:r])
    if len(xs) == 0: return None
    D = (xs + l - x0[k])/ppm
    return D.min(), D.max()

out = {}
for k in x0:
    out[k] = []
    for z in st:
        dmax = 3 if z <= 970 else 17                            # keep the S10 legend out of the low stations
        b, c = extent(black, k, z, dmax), extent(colour, k, z, dmax)
        if b is None: out[k].append((np.nan, "no black")); continue
        bl, br = b
        if c is None: out[k].append(((bl+br)/2, "no colour")); continue
        cl, cr = c; tol = 1/ppm
        left, right = bl < cl - tol, br > cr + tol
        if left and right: out[k].append(((bl+br)/2, "both"))
        elif left:  out[k].append((bl + HW, "left edge"))
        elif right: out[k].append((br - HW, "right edge"))
        else: out[k].append(((cl+cr)/2, "hidden (code centroid)"))

print("S10 check against EX-1B")
for z, (v, f), kn in zip(st, out["S10"], known): print(f"  {z}: {v:6.2f}  known {kn:5.1f}  err {v-kn:+.2f}  {f}")
for k in ("S9", "S8"):
    print(k)
    for z, (v, f) in zip(st, out[k]): print(f"  {z}: {v:6.2f}  {f}")
