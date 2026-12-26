"""Render PDF page to PNG: render.py in.pdf page(1-based) out.png [zoom]"""

import sys
import pymupdf

d = pymupdf.open(sys.argv[1])
z = float(sys.argv[4]) if len(sys.argv) > 4 else 1.6
d[int(sys.argv[2]) - 1].get_pixmap(matrix=pymupdf.Matrix(z, z)).save(sys.argv[3])
