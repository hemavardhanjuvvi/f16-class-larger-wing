"""Extract text per page from a PDF: pdf_text.py in.pdf out.txt"""

import sys
import pymupdf

d = pymupdf.open(sys.argv[1])
n = 0
with open(sys.argv[2], "w", encoding="utf8") as f:
    for i, p in enumerate(d):
        t = p.get_text()
        n += len(t)
        f.write(f"\n=====PAGE {i + 1}=====\n{t}")
print(sys.argv[1], len(d), "pages", n, "chars")
