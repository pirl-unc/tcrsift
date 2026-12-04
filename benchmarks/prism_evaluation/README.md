# PRISM Evaluation (`benchmarks/prism_evaluation`)

Reproducible side experiment comparing **legacy 4-term `Ppost` PRISM** against
the **zero-parameter promiscuity-deflated PRISM signature modifier**
(`S_GEX / max(1, k_alpha, k_beta)`) across:

1. Four labelled paired-CDR3 public TIL cohorts archived in
   `benchmarks/public_til/results/` (Chiffelle melanoma, Caushi NSCLC tumor and
   non-tumor tissue, Pulliam MCC).
2. Three healthy-donor MART-1 multi-sort repertoires (`B1-2`, `B1-3`, `B1-4`,
   when supplied via `--mart1-dir`).

See [`docs/prism-evaluation.md`](../../docs/prism-evaluation.md) for the full
side report, including the H37 counterfactual audit and PRISM version history.

## Reproducing

```bash
# Public TIL evaluation (self-contained, no downloads required):
python benchmarks/prism_evaluation/run.py

# Include local three-donor MART-1 tables (if available):
python benchmarks/prism_evaluation/run.py \
  --mart1-dir ~/code/experiments/sarah-tcrseq-run2-run3/selection_analysis/data
```
