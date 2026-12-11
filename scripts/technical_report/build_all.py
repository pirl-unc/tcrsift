#!/usr/bin/env python3
"""One-command builder for all TCRsift Technical Report figures, PDF, and Word (.docx)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = sys.executable

STEPS = [
    ROOT / "scripts" / "figures" / "make_signature_benchmark_16cohorts.py",
    ROOT / "scripts" / "technical_report" / "make_datasets_overview_figure.py",
    ROOT / "scripts" / "technical_report" / "make_appendix_figures.py",
    ROOT / "scripts" / "technical_report" / "make_h37_reviewer_figures.py",
    ROOT / "scripts" / "technical_report" / "export_pngs.py",
    ROOT / "scripts" / "build_technical_report.py",
]


def main() -> None:
    for script in STEPS:
        print(f"==> Running {script.relative_to(ROOT)}")
        subprocess.run([PY, str(script)], cwd=ROOT, check=True)
    print("Done: Technical Report figures, PDF, and DOCX are up to date.")


if __name__ == "__main__":
    main()
