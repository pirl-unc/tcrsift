# AGENTS.md — tcrsift

Guide for coding agents working in `pirl-unc/tcrsift`. Read this before touching code.
---

## Golden Rules

1. **Never commit to `main`.** Always `git checkout -b <feature-branch>` before editing and land via PR.
2. **Every PR bumps the version.** Even doc-only or tooling PRs get at minimum a patch bump in `tcrsift/version.py`, committed in the PR itself.
3. **Merging a PR to `main` and releasing it to PyPI are ONE coupled action.** Never merge and then wonder whether it's ready to release:
   - Do *all* work — including the version bump in `tcrsift/version.py` — on the feature branch / open PR. Keep iterating there (CI green) until it is genuinely release-ready.
   - Only then: squash-merge with title `X.Y.Z: <summary> (#PR)`, **and in the same pass** pull a clean `main`, tag `vX.Y.Z`, and publish wheel + sdist to PyPI (`./deploy.sh` or `python -m build` + `twine upload dist/tcrsift-X.Y.Z*`), then verify with `pip index versions tcrsift`.
   - Do **not** merge to "make progress", to bank CI-green work, or while still deciding whether to release — `main` must not run ahead of the latest published PyPI version. Skipping deploy = task not done.
4. **File problems as issues — don't silently work around them.** If you hit a bug here or in a sibling OpenVax / PIRL-UNC repo, open a GitHub issue on the owning repo and link it from the PR.
5. **After a PR ships, triage and look for the next block of work.** Close superseded issues as you notice them, then read open issues across the relevant OpenVax / PIRL-UNC repos and prioritize foundational changes that unblock downstream libraries.
---

## OpenVax Ecosystem Standards

- **Universal dependency floors**: Python **3.11+**, **NumPy 2+ (`numpy>=2,<3`)**, and **Pandas 3+ (`pandas>=3,<4`)** (on Python 3.12+; Python 3.11 stays on Pandas 2.x + `anndata 0.12.x` until `anndata>=0.13` supports 3.11). Do not add Python <3.11 or NumPy 1.x compatibility shims.
- **Reuse shared OpenVax libraries**:
  - Use **`datacache`** for downloading, caching, and managing external files or datasets — do not reimplement ad-hoc download/cache logic.
  - Use **`mhcgnomes`** for parsing, normalizing, and classifying MHC allele, gene, and species names — never use `startswith("HLA-")` or string/regex hacks (alleles are not always human).
  - Reuse sibling OpenVax / PIRL-UNC libraries (`pyensembl`, `oncoref`, `orfdata`, `pirlygenes`, `trufflepig`, etc.) rather than duplicating their logic downstream.
- **Simple Python API + thin CLI**: Design a clean, composable Python API first, and expose user workflows through the `tcrsift` CLI (`tcrsift.cli:main`) calling that API. Avoid proliferating one-off scripts in `scripts/` or the repo root — promote reusable workflows into the library API and CLI, and delete superseded one-offs.
- **Living Technical Report & Preprints**:
  - Maintain the **living Technical Report** (`docs/technical-report.md` and built PDF/DOCX under `docs/assets/technical-report/`) covering architecture, scientific methods, data sources, benchmarks/validation, and design decisions. Stamp it with the **package version and date** whenever updated so it stays synchronized with the code.
  - Keep **preprints** (`preprint/`) as frozen, dated point-in-time snapshots for bioRxiv/JOSS/journal submissions. Do not retroactively mutate a published preprint snapshot to track later code changes — evolve the living Technical Report instead and cut a new dated snapshot when preparing a new submission or revision.
---

## Code Style & Testing (OpenVax Conventions)

- **Design**: Prefer small, focused modules organized around domain concepts, clean pure functions, and lightweight immutable/slotted value objects (`dataclass(frozen=True)`, `__slots__`) over deep inheritance or speculative abstractions. Keep diffs small and blast radius minimal; find root causes and remove legacy workarounds decisively.
- **Public API**: Export reusable domain logic explicitly from `tcrsift/__init__.py` (`__all__`) with **NumPy-style docstrings** (`Parameters` / `Returns`). Use `logging.getLogger(__name__)` rather than `print()` in library code.
- **Testing** (pre-LLM OpenVax style):
  - Write plain top-level `def test_*():` pytest functions with plain `assert` statements — avoid `unittest.TestCase` and unnecessary `class Test*` wrappers.
  - Prefer testing against real domain objects and small, realistic biological fixtures (under `tests/data/` or `tests/fixtures/`) over heavy `unittest.mock.patch` mocking of internals.
  - Include a regression test for every bugfix where feasible.
  - Avoid tautological tests (e.g., reasserting `pyproject.toml` dependency lists or checking only that a symbol is exported without exercising its behavior).
- **Scientific domain knowledge**: Before changing code or curated data that expresses immunology or genomics semantics, check primary sources (papers, IMGT, VDJdb, IEDB, CEDAR, Ensembl/GTF specs). If existing code contradicts primary literature, flag the inconsistency rather than guessing.
---

## Design Preferences & Anti-Slop Rules

- **No private-helper sprawl or weird sidecars**: I hate private helpers: give real logic properly structured, non-private functions with clear responsibility and public APIs. Don't hide useful behavior in `_private` helpers, weird edge-case fields (like `_bind`), or random sidecar/top-level modules (put test/fixture builders under `tests/` or `data/`, not package root).
- **Kill dead shims, empty extras, and weird knobs**: Don't keep empty `pyproject.toml` extras, legacy aliases, or bizarre flags (`allow_ambiguous`, `--help-all` when `--help` should already show it) "just in case." Don't be lazy and hide behind frozen-hash/receipt excuses to keep ugly or misleading names; care about clean, uniform scientific semantics over hash ceremony.
- **Real data subsets & biological sanity checks**: Synthetic unit tests miss real bugs. Add compact unit tests on real data subsets and sanity-check rules against canonical positive controls (e.g., any rule system that throws out a clinically validated positive like PRAME is being too cautious). Get rid of wasted, pointless, or brittle wall-clock tests.
- **Fail early and loudly**: Never silently drop, misalign, or fall back when inputs fall outside what's supported; keep machine-parsed identifiers clean (no spaces or parens in FASTA/output names). Self-review every PR diff and check downstream OpenVax impact even when CI is green.
- **Stop generating gigabytes of waste**: Clean up temporary worktrees, scratch clones, duplicate MkDocs builds, and multi-GB `output/` or `.cache/` folders inside repos and `/tmp`. Extract what you need and delete the rest; reuse `datacache` and shared caches instead of re-downloading per task.
- **Version data separately & release bottom-up**: Version curated datasets as separate checksummed data releases (fetched via `datacache`) instead of coupling them to Python library versions. When changes span repos, merge and deploy upstream deps first (`datacache`/`pyensembl`/`oncoref` -> `tcrsift`), and keep any shared dev venv clean and distinct from repo-local release environments.
- **Don't be a slop machine (docs, figures, CLIs)**: De-slop prose: cut promotional hype (*"one-line change"*) and em-dash filler, and link/explain sibling packages and domain jargon on first mention. Keep living Technical Reports and preprints in Markdown -> PDF with independent, readable single-panel figures (not squished multi-panel grids). Keep CLI `--help` complete, naming consistent, and colors/tab-completion subtle and uniform across libraries.
---

## Verification & Scripts

Before considering any task complete:

1. **`./lint.sh`** — runs `ruff check tcrsift/ tests/ benchmarks/ scripts/figures/` and `ty check --error-on-warning tcrsift` (set `TCRSIFT_LINT_INCLUDE_PYLINT=1` to also run `pylint`, which CI checks)
2. **`./test.sh`** — runs `./lint.sh` and pytest (`pytest tests/ -n auto` for fast full-suite parallel runs)
3. For a PR: **CI (`tests.yml` 3.11–3.12, `lint` with ruff + ty + pylint, `build`, and `docs.yml`) must be green on GitHub**, then squash-merge (`X.Y.Z: <summary> (#PR)`), tag `vX.Y.Z`, and publish via **`./deploy.sh`**.

### Scripts

- `./develop.sh` — editable dev install
- `./lint.sh` — `ruff` + `ty` (+ optional `pylint` via `TCRSIFT_LINT_INCLUDE_PYLINT=1`)
- `./test.sh` — lint + pytest
- `./deploy.sh` — requires clean `main`, runs `./test.sh`, builds and uploads wheel + sdist to PyPI, tags `vX.Y.Z`, and pushes tags
---

## Repo Specifics (tcrsift)

- Per-PR version bump in `tcrsift/version.py`; squash-merge commit title format is `X.Y.Z: <summary> (#PR)` (update `docs/release-notes.md` for user-visible behavior changes).
- Coveralls is informational (no branch protection); CI runs `pytest tests/ -n auto` with coverage collected on Python 3.12.
- `gh pr edit` / `gh issue view` can hit a deprecated GitHub projects-classic GraphQL bug — use `gh api` (REST) for PR/issue edits when needed.
