# Implementation Plan: ApoSight: AlphaFold Pocket Transfer & Prediction Tool

## Scope

Build a standalone Python CLI + library (`aposight`) that, given an AlphaFold
PDB, emits a docking-ready site row matching the schema consumed by
`8-PDB-Prepare-Wizard/docking/preparation/pairlist_builder.py`. The tool
supports three modes — template transfer (preferred when a holo homologue
exists), P2Rank de novo, and consensus — and writes a sidecar JSON with full
provenance. No wizard code changes are required.

## Project Layout

```
25-ALphafold_issue/
  aposight/
    __init__.py
    cli.py                # argparse entrypoint: `aposight run|batch|search-template`
    config.py             # YAML + CLI merge, defaults, validation
    schema.py             # site row dataclass + CSV/Excel writer (wizard-compatible)
    template/
      search.py           # PDB sequence search → ranked holo candidates
      selector.py         # FR-015/016 guardrail policy + strict-mode picker
      fetch.py            # RCSB fetch + local cache
      holo_pocket.py      # thin wrapper around wizard's ligand picker
    align/
      tmalign.py          # tmtools binding; returns rotation, translation, scores
      two_pass.py         # orchestrates global → local re-superposition
      transform.py        # apply SE(3) to ligand / atom coords
    p2rank/
      runner.py           # subprocess wrapper around `prank predict`
      parser.py           # read predictions.csv + residues.csv
    box.py                # coords → (center, size) with buffer + padding rules
    confidence.py         # pLDDT reader + pocket-residue proximity filter
    consensus.py          # compare template vs p2rank pockets → one or two rows
    report.py             # sidecar JSON assembly, deterministic ordering
    errors.py             # RefusalError (TM-score / residue-count gates)
  tests/
    fixtures/             # tiny AF + holo + P2Rank output fixtures
    test_align.py
    test_box.py
    test_consensus.py
    test_schema_compat.py # writes CSV → loads via wizard import
    test_cli.py
  specs/001-aposight-transfer/
    spec.md
    plan.md
    tasks.md
  pyproject.toml
  README.md
  environment.yml          # conda env mirroring wizard style
```

## Implementation Notes

1. **Schema compatibility.** `schema.py` defines a `SiteRow` dataclass with the
   exact column set used by the wizard (`pdb_id, selected_ligand,
   protein_display_name, center_x/y/z, size_x/y/z`) plus `site_id`,
   `confidence`, `source_mode`, `template_pdb`, `pocket_residues`, `mean_plddt`.
   Writer produces both CSV and Excel. A compatibility test imports the wizard
   and asserts `load_sites(csv_path)` succeeds.

2. **Wizard reuse.** Import the wizard as a library (`sys.path` append or
   editable install) and call its ligand-selection and site-extraction
   functions through a thin adapter in `template/holo_pocket.py`. The adapter
   returns `(holo_structure, ligand_atoms, pocket_residue_ids,
   holo_center_size)`. No wizard code is modified. The same adapter exposes
   the wizard's drug-likeness ligand filter for reuse by
   `template/search.py` when ranking shortlist candidates.

12b. **Template selection policy (FR-015/016/017).**
   `template/search.py` returns a ranked shortlist of `TemplateCandidate`
   records: `pdb_id, seq_identity, e_value, resolution, ligand_id,
   ligand_is_drug_like`. A new `template/selector.py` module applies the
   guardrail policy:
   - `decide(shortlist, thresholds, strict=False)` returns a
     `SelectionResult` carrying `decision ∈ {auto_picked, refused_ambiguous,
     refused_below_floor, user_selected, explicit_user_input}`, the chosen
     PDB ID (or `None`), and the full shortlist for the sidecar.
   - Guardrails: `identity_floor` (default 0.50) and `separation_gap`
     (default 0.05). Both must pass for `auto_picked`.
   - `strict=True` bypasses auto-pick and delegates to an interactive
     picker that wraps the wizard's existing confirmation UX. In batch mode
     (`batch --strict`), the interactive picker is disabled and rows without
     explicit templates are skipped with a logged reason.
   - Thresholds are YAML-configurable under `template_selection:` and
     overridable via CLI flags `--identity-floor`, `--separation-gap`.
   - The resulting `SelectionResult` is always written to
     `template_selection` in the sidecar, even for `explicit_user_input`
     (pass-through with a one-entry shortlist).

3. **Alignment backend.** Use `biotite.structure` for PDB parsing and
   `tmtools` for TM-align. `align/tmalign.py` returns a `Superposition`
   dataclass: `rotation (3x3)`, `translation (3,)`, `tm_score`, `rmsd`,
   `n_aligned`, `aligned_residue_pairs`. `align/two_pass.py` runs Pass-1
   globally, identifies holo pocket residues (within 5 Å of ligand) that have
   aligned AF counterparts, and re-runs TM-align restricted to those residues'
   backbone. The Pass-2 transform is the one applied to the ligand.

4. **Pocket-local residue mapping.** Use Pass-1 residue correspondence to
   find AF residues that map to holo pocket residues. If fewer than `N_min`
   (default 20) pairs exist, raise `RefusalError("insufficient pocket overlap")`
   — the sidecar records the count and the CLI exits non-zero.

5. **Box computation.** `box.py` takes ligand coords (in AF frame after
   Pass-2) and returns `(center, size)`. Center = coord mean. Size = axis
   bounding box + `2 * buffer` per axis (buffer default 8 Å). Minimum size
   floor of 16 Å matches wizard behavior. Output is rounded to 3 decimals for
   deterministic diffs.

6. **P2Rank runner.** `p2rank/runner.py` shells out to `prank predict` with a
   temp working dir, captures stdout/stderr, and returns the path to
   `<stem>_predictions.csv` and the residues file. `parser.py` reads these
   with pandas and returns a list of `P2RankPocket` records sorted by rank.
   Top-N is configurable (default 1). Center comes from P2Rank's reported
   center; size from the bounding box of the pocket's surface atoms (from
   `*_residues.csv` or the visualized pocket PDB) + buffer.

7. **Confidence.** `confidence.py` reads per-residue pLDDT from the AF PDB's
   B-factor column, computes mean/min over the AF pocket residues (template
   mode) or over residues reported by P2Rank (de novo mode), and returns a
   `confidence` label (`high` ≥ 80, `medium` 70–80, `low` < 70). Thresholds
   configurable.

8. **Consensus.** `consensus.py` receives `TemplateResult` and
   `P2RankResult` (either may be `None`). When both exist: compute center
   distance and pocket-residue Jaccard. Agreement → emit one row with
   `site_id=consensus` and `source_mode=consensus(template+p2rank)`.
   Disagreement → emit two rows with distinct `site_id`s. Only one mode
   available → emit that one row unchanged.

9. **CLI shape.** Subcommands:
   - `aposight run --af PATH [--template PDB_ID|PATH|auto] [--mode MODE] [--strict] [--config YAML] [--out DIR]`
   - `aposight batch --manifest TSV [--strict] [--out DIR]`
   - `aposight search-template --af PATH [--top K]` (shortlist only, no alignment)

   Global flags cover all tunables from FR-012. A `--dry-run` flag prints the
   resolved config without running. `--strict` toggles the FR-016 behavior.
   `--template auto` invokes the guardrail policy from FR-015.

10. **Determinism.** No randomness. Residue ordering is sorted by (chain,
    resnum). Floats rounded in the writer, not silently in arithmetic. Tool
    versions (aposight, biotite, tmtools, prank) are captured in the sidecar.

11. **Sidecar JSON.** `report.py` builds a single JSON per run with a stable
    key order: `inputs`, `resolved_config`, `template`, `alignment`,
    `p2rank`, `consensus`, `output_rows`, `versions`, `warnings`.

12. **Refusal paths.** TM-score < 0.5 or aligned residues < 20 in Pass-1
    → refuse template mode (P2Rank may still run if mode=auto/consensus).
    No ligand found in holo after wizard picker → refuse template mode.
    P2Rank returns zero pockets → refuse de novo mode. Template auto-pick
    fails the FR-015 guardrails (identity floor or separation gap) → refuse
    template mode with `refused_ambiguous` or `refused_below_floor`; if
    `mode` is `auto` or `consensus`, P2Rank still runs so the overall run
    can emit a de novo row. All refusals land in `warnings` with structured
    reasons and a `template_selection.decision` label where applicable.

13. **Testing strategy.**
    - Unit tests for `box`, `confidence`, `consensus` with synthetic inputs.
    - Integration test for the full template pipeline using a small bundled
      fixture (AF-predicted model of a well-studied target + a single holo
      PDB with one clean ligand).
    - P2Rank test uses a canned P2Rank output directory (no JVM required in
      CI); a separate `@pytest.mark.prank` run exercises the real binary
      locally.
    - Schema compatibility test imports the wizard and round-trips a CSV.

14. **Packaging.** `pyproject.toml` with entry point
    `aposight = aposight.cli:main`. `environment.yml` pins biotite,
    tmtools, pandas, pyyaml, requests, and documents P2Rank + JVM as
    external runtime requirements (not conda-managed). README documents the
    P2Rank install step and points at `rdk/p2rank`.

15. **Integration path (documentation, not code).** README includes a short
    "Feeding output into 8-PDB-Prepare-Wizard" section showing how to
    concatenate the emitted CSV with wizard site catalogs and run the rest of
    the pipeline unchanged.

## Risks & Mitigations

- **TM-align Python binding drift** → pin `tmtools` version; wrap in
  `align/tmalign.py` so the rest of the code is insulated.
- **P2Rank JVM friction** → make P2Rank optional; template-only mode works
  without it; CI uses canned outputs.
- **Wizard API instability** → keep all wizard calls behind
  `template/holo_pocket.py` adapter; one file to fix on upstream changes.
- **AF model numbering mismatch with holo** → Pass-1 residue mapping is
  driven by alignment pairs, not residue numbers, so numbering mismatch is
  handled by construction.
