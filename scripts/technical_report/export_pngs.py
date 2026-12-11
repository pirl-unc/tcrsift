#!/usr/bin/env python3
"""Export high-resolution (~300 DPI) PNG copies of every figure referenced in docs/technical-report.md.

Writes all PNGs in report order to:
  docs/assets/technical-report/figures/png/
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
MD_PATH = DOCS / "technical-report.md"
OUT_DIR = DOCS / "assets" / "technical-report" / "figures" / "png"


def _clean_slug(stem: str) -> str:
    """Strip redundant prefix like 'appendix_e5_' when the output name already carries figE6_."""
    return re.sub(r"^appendix_(?:e\d+_)?", "", stem)


def _format_fig_prefix(fig_id: str) -> str:
    if fig_id.isdigit():
        return f"fig{int(fig_id):02d}"
    return f"fig{fig_id}"


def export_all(zoom: float = 4.0) -> list[tuple[str, Path, tuple[int, int]]]:
    lines = MD_PATH.read_text(encoding="utf-8").splitlines()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Remove stale PNGs before regenerating so renumbered figures never leave duplicates
    for old in OUT_DIR.glob("*.png"):
        old.unlink()

    exported: list[tuple[str, Path, tuple[int, int]]] = []
    for idx, line in enumerate(lines):
        m_img = re.match(r"!\[[^\]]*\]\(([^)]+)\)", line.strip())
        if not m_img:
            continue
        rel_svg = m_img.group(1)
        svg_path = DOCS / rel_svg
        if not svg_path.exists():
            raise FileNotFoundError(f"Missing SVG referenced in technical-report.md: {svg_path}")

        # Find the immediately following *Figure X.* caption
        fig_id = str(len(exported) + 1)
        for nxt in lines[idx + 1 : idx + 5]:
            m_cap = re.match(r"^\*Figure\s+([A-Z]?\d+)\.", nxt.strip())
            if m_cap:
                fig_id = m_cap.group(1)
                break

        prefix = _format_fig_prefix(fig_id)
        slug = _clean_slug(svg_path.stem)
        png_path = OUT_DIR / f"{prefix}_{slug}.png"
        subprocess.run(
            ["rsvg-convert", "-z", str(zoom), "-b", "white", "-o", str(png_path), str(svg_path)],
            check=True,
        )
        with Image.open(png_path) as im:
            dims = im.size
        exported.append((f"Figure {fig_id}", png_path, dims))
    return exported


def main() -> None:
    exported = export_all()
    for label, path, (w, h) in exported:
        print(f"  {label:10s} -> {path.relative_to(ROOT)} ({w}x{h})")
    print(f"Exported {len(exported)} PNG figures to {OUT_DIR.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
