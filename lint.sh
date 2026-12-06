#!/bin/bash
set -e

if [[ -z "${PYTHON:-}" ]]; then
  if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    PYTHON="${VIRTUAL_ENV}/bin/python"
  elif [[ -x ".venv/bin/python" ]]; then
    PYTHON=".venv/bin/python"
  else
    PYTHON="python3"
  fi
fi

PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"

# ruff and ty are the default linters — both are fast and gate `test.sh`.
# pylint is opt-in via TCRSIFT_LINT_INCLUDE_PYLINT=1 because its astroid dep
# has lagged Python language features in the past (PEP 695 type-alias parsing
# broke in older releases), making it a fragile blocker on shared dev envs.

echo "Running ruff..."
"${PYTHON}" -m ruff check tcrsift/ tests/ benchmarks/ scripts/figures/
echo "Ruff check passed!"

echo "Running ty..."
"${PYTHON}" -m ty check --error-on-warning --python "${PYTHON_EXE}" tcrsift
echo "ty check passed!"

if [[ "${TCRSIFT_LINT_INCLUDE_PYLINT:-0}" == "1" ]]; then
  echo "Running pylint..."
  "${PYTHON}" -m pylint tcrsift/ \
    --errors-only \
    --disable=unsubscriptable-object,not-an-iterable,no-member,invalid-unary-operand-type
  echo "Pylint check passed!"
else
  echo "Skipping pylint (set TCRSIFT_LINT_INCLUDE_PYLINT=1 to include)."
fi
