#!/usr/bin/env python3
"""Run all TCRsift public benchmark suites on one unified codebase via ``datacache``.

Usage:
    python benchmarks/run_all.py
    python benchmarks/run_all.py --bench-env /tmp/tcrsift-bench-env --figures
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

BENCH_ROOT = Path(__file__).resolve().parent
REPO_ROOT = BENCH_ROOT.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from benchmarks.cohorts import (  # noqa: E402
    ensure_raw_suite_links,
    suite_data_dir,
    suite_work_dir,
    sync_harmonized_store,
)


def _run(cmd: list[str], *, env: dict[str, str] | None = None) -> None:
    print(f"\n>>> {' '.join(cmd)}", flush=True)
    t0 = time.perf_counter()
    subprocess.run(cmd, cwd=REPO_ROOT, env=env, check=True)
    print(f"    completed in {time.perf_counter() - t0:.1f}s", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run all TCRsift benchmarks on the current codebase.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Override datacache benchmark root.")
    parser.add_argument(
        "--bench-env",
        type=Path,
        default=Path("/tmp/tcrsift-bench-env"),
        help="Temporary environment containing external comparators for head_to_head.",
    )
    parser.add_argument("--skip-h2h", action="store_true", help="Skip external tool head_to_head suite.")
    parser.add_argument("--figures", action="store_true", help="Regenerate all benchmark SVG figures afterwards.")
    args = parser.parse_args()

    raw_root = ensure_raw_suite_links(args.cache_dir)
    py = sys.executable

    for suite in ("public_til", "public_blood_cd4", "public_infectious", "public_mouse"):
        _run(
            [
                py,
                str(BENCH_ROOT / suite / "run.py"),
                "--data-dir",
                str(suite_data_dir(suite, args.cache_dir)),
                "--work-dir",
                str(suite_work_dir(suite, args.cache_dir)),
            ]
        )

    _run([py, str(BENCH_ROOT / "prism_evaluation" / "run_all_cohorts.py"), "--cache-root", str(raw_root), "--force"])
    _run([py, str(BENCH_ROOT / "prism_evaluation" / "run_trm_and_blood_cohorts.py"), "--cache-root", str(raw_root)])

    if not args.skip_h2h:
        h2h_py = args.bench_env / "bin" / "python"
        if not h2h_py.exists():
            raise FileNotFoundError(
                f"Head-to-head comparator env not found at {args.bench_env}; "
                "pass --skip-h2h or create it per benchmarks/REANALYSIS_METHODS.md"
            )
        env = dict(os.environ)
        env["KERAS_BACKEND"] = "torch"
        env["KMP_DUPLICATE_LIB_OK"] = "TRUE"
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["PYTHONPATH"] = str(REPO_ROOT)
        env["PATH"] = f"{args.bench_env / 'bin'}:{env.get('PATH', '')}"
        _run(
            [
                str(h2h_py),
                str(BENCH_ROOT / "head_to_head" / "run.py"),
                "--til-data-dir",
                str(suite_data_dir("public_til", args.cache_dir)),
                "--til-work-dir",
                str(suite_work_dir("public_til", args.cache_dir)),
                "--inf-data-dir",
                str(suite_data_dir("public_infectious", args.cache_dir)),
                "--inf-work-dir",
                str(suite_work_dir("public_infectious", args.cache_dir)),
                "--blood-cd4-data-dir",
                str(suite_data_dir("public_blood_cd4", args.cache_dir)),
                "--blood-cd4-work-dir",
                str(suite_work_dir("public_blood_cd4", args.cache_dir)),
                "--mouse-data-dir",
                str(suite_data_dir("public_mouse", args.cache_dir)),
                "--mouse-work-dir",
                str(suite_work_dir("public_mouse", args.cache_dir)),
                "--thimble-bin",
                str(args.bench_env / "bin" / "thimble"),
                "--tcrdist-python",
                str(h2h_py),
            ],
            env=env,
        )

    harm_dir = sync_harmonized_store(args.cache_dir)
    print(f"\nHarmonized datacache catalog synced -> {harm_dir}", flush=True)

    if args.figures:
        fig_dir = REPO_ROOT / "scripts" / "figures"
        for script in (
            "make_benchmark_figures.py",
            "make_blood_cd4_benchmark_figures.py",
            "make_infectious_benchmark_figures.py",
            "make_mouse_benchmark_figures.py",
            "make_overview_benchmark_figures.py",
            "make_signature_benchmark_16cohorts.py",
        ):
            _run([py, str(fig_dir / script)])


if __name__ == "__main__":
    main()
