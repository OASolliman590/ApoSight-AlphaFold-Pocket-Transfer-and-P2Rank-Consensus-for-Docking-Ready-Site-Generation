# Release Readiness and GitHub Push Guide

This document captures the current release state and the safest path to push.

## Current Status

- Test status: `PASS` (`36 passed` with Python 3.12 env).
- Core features validated:
  - real RCSB-backed template search
  - strict interactive template selection
  - benchmark subcommand
  - explicit P2Rank profile support (`-c alphafold`)
  - PAE residue-index mapping support
  - local P2Rank installation under `tools/p2rank/current`

## Why We Are Not Push-Clean Yet

`git status` currently includes many generated/local files (for example `__pycache__`, local virtualenv, temp artifacts, workspace-local files). Pushing without curation risks publishing unrelated or machine-specific content.

## Push Strategy (Safe)

Stage only code + docs related to this release:

```bash
git add \
  README.md \
  CHANGELOG.md \
  aposight/cli.py \
  aposight/template/search.py \
  aposight/p2rank/runner.py \
  tests/test_template_search.py \
  tests/test_benchmark_cli.py \
  tests/test_p2rank.py \
  tests/test_box.py \
  tests/test_run_pipeline.py \
  docs/RELEASE_READINESS.md
```

Optionally include `tools/p2rank` in this repo only if you explicitly want to version a large binary distribution (~260MB tarball). If not, do not stage it.

## Pre-Commit Verification

```bash
PATH="$(pwd)/.venv312/bin:$PATH" PYTHONPYCACHEPREFIX=/private/tmp/aposight_pycache .venv312/bin/python -m pytest -q
```

Expected: `36 passed`

## Commit Template

```bash
git commit -m "feat: productionize template search, strict selection, benchmarking, and p2rank profile support"
```

## Push

```bash
git push origin master
```

If you prefer a feature branch:

```bash
git checkout -b codex/release-aposight-hardening
git push -u origin codex/release-aposight-hardening
```

## Recommended Follow-up

- Add or update `.gitignore` to exclude:
  - `.venv*`
  - `__pycache__/`
  - `.DS_Store`
  - notebook checkpoints
  - local runtime outputs under `/private/tmp` (already outside repo, but keep policy clear)

