#!/usr/bin/env python3
"""One-command builder for all TCRsift whitepaper figures, PDF, and Word (.docx)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = sys.executable

STEPS = [
    ROOT / "scripts" / "figures" / "make_signature_benchmark_16cohorts.py",
    ROOT / "scripts" / "whitepaper" / "make_datasets_overview_figure.py",
    ROOT / "scripts" / "whitepaper" / "make_appendix_figures.py",
    ROOT / "scripts" / "whitepaper" / "make_h37_reviewer_figures.py",
    ROOT / "scripts" / "whitepaper" / "export_pngs.py",
    ROOT / "scripts" / "build_whitepaper.py",
]


def main() -> None:
    for script in STEPS:
        print(f"==> Running {script.relative_to(ROOT)}")
        subprocess.run([PY, str(script)], cwd=ROOT, check=True)
    print("Done: whitepaper figures, PDF, and DOCX are up to date.")


if __name__ == "__main__":
    main()
