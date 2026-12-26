"""The final report and the pages around it: numbers match the recorded results, links lead somewhere, the PDFs name the right author."""

import json
import re
from pathlib import Path
import pytest
from tools import before_after as B

ROOT = Path(__file__).parents[1]
PAGES = [ROOT / "README.md", ROOT / "SOURCES.md", ROOT / "PLAN.md", *sorted((ROOT / "docs").glob("*.md"))]


def test_report_table_is_the_recorded_result():
    report = (ROOT / "docs/report.md").read_text(encoding="utf8")
    for row in B.table(B.performance()).splitlines():
        assert row.rsplit("|", 2)[0] in report


def test_recorded_comparison_is_current():
    saved = json.loads((ROOT / "data/before_after.json").read_text(encoding="utf8"))
    assert saved["performance"] == json.loads(json.dumps(B.performance()))
    assert saved["gusts"] == json.loads(json.dumps(B.gusts()))


def test_relief_figures_in_the_report():
    """15% to 19% below Mach 1, 6% at Mach 1.4; 17% to 29% above the F-16."""
    low = [round(100 * r["cut"]) for r in B.gusts() if r["mach"] < 1]
    high = [round(100 * r["cut"]) for r in B.gusts() if r["mach"] > 1]
    above = [round(100 * r["against_f16"]) for r in B.gusts()]
    assert (min(low), max(low), high, min(above), max(above)) == (15, 19, [6], 17, 29)


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_links_lead_somewhere(page):
    for link in re.findall(r"\]\(([^)#\s]+)", page.read_text(encoding="utf8")):
        assert link.startswith("http") or (page.parent / link).exists(), link


@pytest.mark.parametrize("name, author", [("docs/report.pdf", "Hemavardhan Juvvi"), ("docs/stage7/drawings.pdf", "")])
def test_pdf_author(name, author):
    pymupdf = pytest.importorskip("pymupdf")
    with pymupdf.open(ROOT / name) as f:
        assert (f.metadata["author"] or "") == author
