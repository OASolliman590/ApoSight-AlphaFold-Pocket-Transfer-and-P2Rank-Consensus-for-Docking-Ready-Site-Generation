# Tasks: ApoSight: AlphaFold Pocket Transfer & Prediction Tool

## M0 — Project skeleton
- [ ] Create `aposight/` package layout and empty modules per `plan.md`.
- [ ] Add `pyproject.toml` with `aposight` console entry point.
- [ ] Add `environment.yml` pinning biotite, tmtools, pandas, pyyaml, requests.
- [ ] Wire `8-PDB-Prepare-Wizard` as an editable/import-path dependency and
      verify `from docking.preparation import pairlist_builder` succeeds in a
      smoke test.

## M1 — Schema + wizard compatibility
- [ ] Implement `schema.SiteRow` dataclass with full column set.
- [ ] Implement CSV and Excel writers with deterministic float rounding.
- [ ] Write `test_schema_compat.py`: generate a CSV, load it via the wizard's
      `pairlist_builder`, assert the site loads cleanly.

## M2 — Template mode: holo extraction
- [ ] Implement `template/holo_pocket.py` adapter around the wizard's ligand
      picker; return `(structure, ligand_atoms, pocket_residues, center, size)`.
- [ ] Implement `template/fetch.py` with RCSB download + on-disk cache keyed
      by PDB ID.
- [ ] Integration test: given a bundled holo PDB fixture, adapter returns the
      same center/size the wizard would have written.

## M3 — Two-pass alignment
- [ ] Implement `align/tmalign.py` wrapper returning `Superposition`.
- [ ] Implement `align/transform.py` helpers (apply rot/trans to coord arrays,
      to a Biotite `AtomArray`, and to a ligand residue selection).
- [ ] Implement `align/two_pass.py`: Pass-1 global, identify pocket-residue
      pairs, Pass-2 local on those pairs' backbones, return final transform
      plus both RMSDs and TM-scores.
- [ ] Regression test: Pass-2 RMSD over pocket residues < Pass-1 RMSD on the
      bundled fixture.
- [ ] Refusal test: synthetic low-similarity pair triggers `RefusalError`
      with TM-score < 0.5 or aligned-residue count < 20.

## M4 — Box computation + confidence
- [ ] Implement `box.compute_from_coords(coords, buffer, min_size)`.
- [ ] Implement `confidence.mean_plddt_over_residues(af_structure, residues)`
      and confidence labelling.
- [ ] Unit tests: synthetic coord arrays → expected center/size;
      B-factor-loaded fixture → expected mean pLDDT.

## M5 — Template-mode end-to-end
- [ ] Wire holo extraction → two-pass align → transform ligand → box.compute
      → confidence → `SiteRow`.
- [ ] CLI: `aposight run --af model.pdb --template 1ABC --mode template`.
- [ ] End-to-end test on bundled fixture: produces one schema-matching row +
      sidecar JSON with RMSD, TM-score, mean pLDDT, residue list.

## M6 — P2Rank mode
- [ ] Implement `p2rank/runner.py` (subprocess + temp dir + error capture).
- [ ] Implement `p2rank/parser.py` (predictions.csv + residues.csv → typed
      records, sorted by rank).
- [ ] Unit test against canned P2Rank output directory (no JVM in CI).
- [ ] Local/manual test: run against the real `prank predict` binary on a
      small AF model; document in `tests/README.md`.
- [ ] CLI: `--mode p2rank` path emits `site_id=p2rank_top1` rows.

## M7 — Consensus mode
- [ ] Implement `consensus.reconcile(template_result, p2rank_result, thresholds)`.
- [ ] Unit tests: agreement → 1 row; disagreement → 2 rows with distinct
      `site_id`s; single-mode availability → passthrough.
- [ ] CLI: `--mode auto` runs both when possible, falls back gracefully.

## M8 — Template search + guardrail selector
- [ ] Implement `template/search.py` using RCSB sequence API (primary) with a
      local BLAST path left as a TODO; returns ranked `TemplateCandidate`
      records with seq identity, resolution, ligand id, drug-likeness flag.
- [ ] Implement `template/selector.py` with
      `decide(shortlist, thresholds, strict=False) -> SelectionResult`.
- [ ] Implement strict-mode interactive picker that wraps the wizard's
      confirmation UX; batch + `--strict` skips rows without explicit
      templates and logs the skip reason.
- [ ] CLI: `aposight search-template --af model.pdb --top K` prints a
      shortlist; `run --template auto` invokes the guardrail policy;
      `--strict`, `--identity-floor`, `--separation-gap` flags added.
- [ ] Unit tests for `selector.decide`:
      - clean auto-pick (identity 0.80, gap 0.15) → `auto_picked`
      - ambiguous (identity 0.70, gap 0.02) → `refused_ambiguous`
      - below floor (identity 0.35, gap 0.20) → `refused_below_floor`
      - `strict=True` on clean auto-pick case → still routes to interactive
      - explicit PDB ID bypasses selector → `explicit_user_input`
- [ ] Integration test with a mocked RCSB response covering each decision
      branch and asserting sidecar `template_selection` block contents.
- [ ] Integration test: `refused_ambiguous` in `mode=auto` still runs P2Rank
      and emits a de novo row so the overall run produces output.

## M9 — Sidecar report + refusal paths
- [ ] Implement `report.py` with stable key order; include versions, config,
      alignment stats, pLDDT, P2Rank scores, consensus decision, warnings.
- [ ] Ensure every `RefusalError` path writes a sidecar with structured
      `warnings[]` entries and the CLI exits non-zero with a clear message.
- [ ] Determinism test: two consecutive runs on identical inputs produce
      byte-identical CSV and JSON (after version-field masking).

## M10 — Batch mode
- [ ] Implement `aposight batch --manifest TSV`: one row per AF target +
      optional template; merged CSV + per-target sidecars + run log.
- [ ] Integration test with a 3-target fixture manifest.

## M11 — Docs + wizard integration notes
- [ ] Write `README.md` with install, quickstart, CLI reference, config YAML
      reference, and a "Feeding output into 8-PDB-Prepare-Wizard" section.
- [ ] Add a short worked example under `examples/` that runs end-to-end on
      the bundled fixture and shows the resulting docking-ready CSV.
- [ ] Document P2Rank external install + JVM requirement.

## M12 — Closeout
- [ ] Run full test suite, record command + output in
      `specs/001-aposight-transfer/closeout.md`.
- [ ] Confirm every acceptance criterion from `spec.md` (1–15) has at least
      one passing test referenced in closeout notes.
- [ ] Tag v0.1.0, update `CHANGELOG.md` listing delivered FRs and the
      explicit deferrals from the "Non-Goals" / "Out-of-Scope" sections.
