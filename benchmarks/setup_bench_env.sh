#!/usr/bin/env bash
# Reproducibly create a temporary Python 3.11 benchmark environment containing
# editable tcrsift plus all nine external head-to-head comparator tools.
#
# Usage:
#   bash benchmarks/setup_bench_env.sh [/tmp/tcrsift-bench-env]
set -euo pipefail

ENV_DIR="${1:-/tmp/tcrsift-bench-env}"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

echo "Creating unified benchmark environment at ${ENV_DIR}..."
micromamba create -y -p "${ENV_DIR}" -c conda-forge -c bioconda \
    python=3.11 pip parasail-python

echo "Installing editable tcrsift and external comparator tools..."
"${ENV_DIR}/bin/pip" install -e "${REPO_ROOT}" \
    stitchr==1.3.1 \
    dnachisel==3.2.16 \
    scirpy \
    muon \
    olga==1.3.0 \
    sonnia==0.4.0 \
    torch \
    scanpy \
    pyucell==0.8.0 \
    tcrdist3==0.3

echo "Fetching IMGT germline references for stitchr/thimble (HUMAN + MOUSE)..."
PATH="${ENV_DIR}/bin:${PATH}" "${ENV_DIR}/bin/stitchrdl" -s HUMAN
PATH="${ENV_DIR}/bin:${PATH}" "${ENV_DIR}/bin/stitchrdl" -s MOUSE

echo "Fetching TCRsift IMGT germline references (human + mouse)..."
"${ENV_DIR}/bin/tcrsift" data download --group germline --group germline_mouse

echo "Done! Run all benchmarks with:"
echo "  ${ENV_DIR}/bin/python benchmarks/run_all.py --bench-env ${ENV_DIR} --figures"
