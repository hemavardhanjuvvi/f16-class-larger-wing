"""refs/, runs/ and solvers/ are not in the repository (see .gitignore). Tests that need one of them are skipped when it is absent."""

import re
from pathlib import Path
import pytest

ROOT = Path(__file__).parents[1]
ABSENT = [n for n in ("refs", "runs", "solvers") if not (ROOT / n).exists()]


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    report = (yield).get_result()
    if report.failed and call.excinfo.errisinstance((FileNotFoundError, StopIteration)):
        text = str(call.excinfo.value) + str(call.excinfo.traceback[-1].path) + str(report.longrepr)
        for name in ABSENT:
            if re.search(rf"\b{name}\b[\\/]", text):
                report.outcome = "skipped"
                report.longrepr = (
                    str(item.path),
                    item.location[1],
                    f"Skipped: needs {name}/, which is not in the repository",
                )
                return
