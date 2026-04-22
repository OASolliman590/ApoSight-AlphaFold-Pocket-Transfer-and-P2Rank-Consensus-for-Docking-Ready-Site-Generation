# Feature Specification: ApoSight: AlphaFold Pocket Transfer & Prediction Tool

## Context

AlphaFold (AF) models are often the only structural source for a target of
interest, but they arrive **apo** with no annotated binding site. Downstream
docking pipelines (e.g. `8-PDB-Prepare-Wizard`) require a grid box defined by
`center_x/y/z` and `size_x/y/z`, which the wizard currently derives from a
co-crystallized ligand in a holo PDB.

This feature defines a **standalone** tool that produces the same docking-ready
row for an AF model by either (a) transferring a pocket from a homologous holo
PDB via structural superposition, or (b) predicting one *de novo* with P2Rank
when no holo is available. Output is schema-compatible with the wizard's
`excel_sites.py` catalog so rows feed directly into `pairlist_builder.py`
without translation.

The tool is **standalone**, not a subcommand of the wizard, but imports the
wizard's ligand-picker UX and site schema as a library dependency.

## Goals

- Given an AF model, emit a docking-ready site row (center + size + metadata).
- Mitigate the "global-alignment smears the pocket" tradeoff via a two-pass
  alignment that re-superposes on pocket-local backbone atoms.
- Provide a P2Rank fallback and a consensus mode that reconciles both.
- Preserve AF confidence information (pLDDT) so downstream users can judge
  whether the transferred/predicted pocket lives in a trustworthy region.

## Non-Goals

- Running docking itself (stays in the wizard / docking runners).
- Re-implementing holo-side pocket extraction (reuse the wizard).
- Full MD relaxation of AF models (may be added later; not this feature).
- GUI. CLI + scriptable Python API only.

## Functional Requirements

- FR-001: Accept an AlphaFold PDB path and an optional template specifier
  (either a PDB ID or a path to a local holo PDB). When neither is supplied,
  the tool must run in de novo mode (P2Rank) or in template-search mode if
  the user opts in.
- FR-002: In template mode, resolve the holo's pocket (center, size, pocket
  residues, ligand coords) by importing the wizard's existing ligand-selection
  flow — no duplication of that logic.
- FR-003: Alignment backend must be lightweight and scriptable (Biotite +
  `tmtools` / `tm-align` bindings). PyMOL must not be a runtime requirement.
- FR-004: Superposition must run in **two passes**:
  1. Global backbone superposition (TM-align) AF → holo.
  2. Local re-superposition on backbone atoms of holo residues within a
     configurable radius (default 5 Å) of the holo ligand. The Pass-2 transform
     is what gets applied to carry the ligand into AF frame.
- FR-005: The transferred box must be computed as:
  - `center_{x,y,z}` = geometric centroid of ligand coords in the AF frame.
  - `size_{x,y,z}` = axis-aligned ligand bounding box + configurable buffer
    (default 8 Å per side, matching wizard defaults).
- FR-006: De novo mode must invoke P2Rank (`prank predict`) on the AF model
  and parse `*_predictions.csv` to extract the top-N pockets (default N=1).
  Center must come from P2Rank's reported pocket center; size from the
  bounding box of the pocket's surface atoms plus the same buffer.
- FR-007: Consensus mode (default when both are available) must:
  - Run Mode A (template transfer) and Mode B (P2Rank) independently.
  - Emit a single confident row when the two pockets agree (center distance
    ≤ configurable threshold, default 5 Å, OR Jaccard of pocket-residue sets
    ≥ 0.5).
  - Emit both rows with distinct `site_id` values (`template_transfer`,
    `p2rank_top1`, …) when they disagree, so the user decides downstream.
- FR-008: Output a CSV/Excel row-set matching the wizard's site schema
  (`pdb_id, selected_ligand, protein_display_name, center_x, center_y,
  center_z, size_x, size_y, size_z`) plus an additional `site_id` column,
  directly loadable by `pairlist_builder.py`.
- FR-009: Emit a sidecar JSON per run capturing: template PDB ID, ligand
  chosen, Pass-1 and Pass-2 alignment RMSDs and TM-scores, aligned residue
  count, mean and min pLDDT over AF residues within 5 Å of the transferred
  ligand, P2Rank top-pocket score, pocket-residue lists for both modes,
  consensus decision, and tool versions.
- FR-010: When mean pLDDT over the transferred pocket residues is below a
  configurable threshold (default 70), the output row must be flagged with a
  `confidence=low` column value and the CLI must print a warning.
- FR-011: The CLI must support a single-shot invocation
  (`aposight run --af <pdb> [--template <pdb_id|path>] [--mode auto|template|p2rank|consensus]`)
  as well as a batch mode accepting a manifest of AF models + optional
  templates.
- FR-012: All tunable thresholds (alignment radius, box buffer, pLDDT cutoff,
  consensus distance / Jaccard thresholds, P2Rank top-N) must be settable via
  CLI flags and a YAML config file, with documented defaults.
- FR-013: When a template search is requested (`--template auto` or no
  template supplied with template mode enabled), the tool must run a sequence
  search (initially: RCSB sequence API; local BLAST path deferred) and
  construct a shortlist of holo candidates that carry a drug-like
  co-crystallized ligand, using the wizard's ligand filter. The tool must
  record the full top-K shortlist (default K=5) in the sidecar JSON on every
  run, regardless of which candidate is ultimately used.
- FR-014: The tool must refuse to emit a docking row when Pass-2 alignment
  covers fewer than a configurable minimum number of residues (default 20) or
  when TM-score falls below a threshold (default 0.5), and must explain the
  refusal in both CLI output and sidecar JSON.
- FR-015: Template auto-selection must apply a **guardrail policy** rather
  than silently picking the top hit. The tool auto-selects hit #1 only when
  both of the following hold:
  - Hit #1 sequence identity ≥ a configurable floor (default 50%).
  - The identity gap between hit #1 and hit #2 ≥ a configurable separation
    (default 5 percentage points).
  When either condition fails, the tool must refuse the auto-pick, emit the
  full shortlist with scores and ligand metadata into the sidecar JSON,
  exit non-zero with a clear message instructing the user to pass an explicit
  `--template <PDB_ID>`, and (in consensus/auto modes) still attempt the
  P2Rank de novo path so the run can yield a result.
- FR-016: A `--strict` CLI flag must force interactive template confirmation
  (shortlist shown, user picks or aborts) regardless of whether the guardrail
  thresholds in FR-015 would have passed, mirroring the wizard's ligand-picker
  UX. In batch mode, `--strict` causes auto-pick to be disabled entirely; each
  manifest row must specify an explicit template or is skipped with a logged
  reason.
- FR-017: The sidecar JSON must always record, under a `template_selection`
  block, the top-K shortlist (rank, PDB ID, sequence identity, resolution,
  chosen ligand, ligand drug-likeness flags), the guardrail decision
  (`auto_picked` | `refused_ambiguous` | `refused_below_floor` |
  `user_selected` | `explicit_user_input`), and the threshold values that
  were in effect, so template-selection provenance is reproducible without
  re-running the search.

## Acceptance Criteria

1. `aposight run --af model.pdb --template 1ABC` produces one CSV row whose
   columns load without modification into `pairlist_builder.load_sites()`.
2. The same invocation produces a sidecar JSON containing TM-score, RMSD, mean
   pLDDT over the pocket, and the residue list.
3. `aposight run --af model.pdb --mode p2rank` runs P2Rank, parses results,
   and emits a schema-matching row with `site_id=p2rank_top1`.
4. `--mode consensus` on a test case with overlapping pockets emits exactly one
   row; on a test case with disagreeing pockets emits two rows with distinct
   `site_id`s.
5. Two-pass alignment is observably tighter than one-pass: regression test
   asserts Pass-2 RMSD over pocket residues < Pass-1 RMSD over the same
   residues on a bundled fixture.
6. A low-pLDDT case (mean < 70 over transferred pocket) flips
   `confidence=low` on the row and prints a CLI warning.
7. A case with TM-score below 0.5 or <20 aligned residues produces no row and
   emits a refusal explanation in the sidecar JSON.
8. Running without PyMOL installed succeeds end-to-end in both modes.
9. Batch mode processes a manifest of ≥3 AF models and produces one merged
   CSV, one sidecar JSON per target, and a top-level run log.
10. Tool versions, config values, and random-seed-free deterministic outputs
    are recorded in the sidecar JSON such that re-running the same inputs
    reproduces bit-identical CSV rows.
11. `--template auto` on a case where the top hit has ≥50% identity and ≥5pp
    gap to hit #2 auto-picks hit #1 and records `auto_picked` in
    `template_selection.decision`.
12. `--template auto` on a case where hit #1 and hit #2 are within 5pp of each
    other refuses the auto-pick, exits non-zero, records
    `refused_ambiguous`, and still runs P2Rank when mode is `auto` or
    `consensus` so the overall run can still emit a de novo row.
13. `--template auto` on a case where hit #1 is below the 50% identity floor
    refuses with `refused_below_floor` and otherwise behaves as in (12).
14. `--strict` causes the tool to present the shortlist interactively and
    wait for user selection regardless of guardrail outcome; in batch mode,
    `--strict` disables auto-pick entirely and skips rows without an
    explicit template.
15. Every run that invokes a template search — including fully explicit
    `--template <PDB_ID>` — writes a `template_selection` block in the
    sidecar JSON containing the shortlist, decision label, and thresholds in
    effect.

## Out-of-Scope (explicit deferrals)

- Pocket ensemble generation from multiple holo templates (future work).
- MD relaxation / side-chain repacking around the transferred pocket.
- Web/GUI frontends.
- Integration with wizard's interactive workflow menus (wizard remains
  untouched; this tool is called alongside it).
