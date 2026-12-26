"""Make docs/report.pdf from docs/report.md with Microsoft Edge. Run: python -m tools.report_pdf"""

import re
import subprocess
import tempfile
from pathlib import Path
import pymupdf
from markdown_it import MarkdownIt

ROOT = Path(__file__).parents[1]
DOCS = ROOT / "docs"
EDGE = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
CSS = """
@page{size:A4;margin:18mm 17mm}
body{font:10.5pt/1.5 'Segoe UI',sans-serif;color:#16181d}
h1{font-size:23pt;line-height:1.15;margin:0 0 6pt}h2{font-size:15pt;margin:20pt 0 6pt;break-after:avoid}
table{border-collapse:collapse;width:100%;font-size:9pt;margin:8pt 0}tr{break-inside:avoid}
th,td{text-align:left;vertical-align:top;padding:4pt 6pt;border-bottom:.6pt solid #cfd3d9}
img{display:block;max-width:100%;max-height:105mm;margin:10pt auto;break-inside:avoid}
a{color:#1f5fa8}code{font-size:9pt}
"""


def main():
    body = MarkdownIt("commonmark").enable("table").render((DOCS / "report.md").read_text(encoding="utf8"))
    body = re.sub(r'src="([^"]+)"', lambda m: f'src="{(DOCS / m[1]).as_uri()}"', body)
    # links to files next to the report mean nothing inside a PDF
    body = re.sub(r'<a href="(?!http)[^"]+">(.*?)</a>', r"\1", body)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
        page, raw = Path(t) / "report.html", Path(t) / "report.pdf"
        page.write_text(
            f"<!DOCTYPE html><html lang=en><meta charset=utf-8><title>Report</title><style>{CSS}</style>{body}",
            encoding="utf8",
        )
        args = ["--headless", "--disable-gpu", f"--user-data-dir={t}/edge", "--no-pdf-header-footer"]
        subprocess.run(
            [EDGE, *args, f"--print-to-pdf={raw}", page.as_uri()], check=True, capture_output=True, timeout=120
        )
        with pymupdf.open(raw) as f:
            f.set_metadata(
                dict(title="An F-16-class jet with a larger wing and gust load relief", author="Hemavardhan Juvvi")
            )
            f.save(DOCS / "report.pdf", garbage=4, deflate=True)
            print(f.page_count, "pages")


if __name__ == "__main__":
    main()
