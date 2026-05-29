# Changelog

## [Unreleased]

### Added
- Template-mode artifact export: `*_transferred_ligand.pdb` written in AF frame for downstream relaxation workflows.
- OpenMM helper script `examples/relax_for_docking.py` for restrained minimization with frozen ligand dummy spheres.
- NMRbox orchestration helper `examples/nmrwrap_relax.py` for one-command `push + submit + optional pull`.

## [0.1.0] - 2026-04-21

### Added
- Standalone CLI `aposight` to transfer docking-ready sites to apo AlphaFold models from holo structures.
- Support for `biotite` and `tmtools` as a lightweight parsing/alignment backend, removing PyMOL dependency.
- Two-pass alignment strategy (global backbone, then local pocket restricted backbone).
- Implementation of the `SiteRow` schema directly compatible with `8-PDB-Prepare-Wizard` ingestion formats (`excel_sites.py` and `pairlist_builder.py`).
- Integrated P2Rank fallback wrapper and parser (`prank predict`).
- Consensus strategy implementation to intelligently fallback or emit both template and predicted predictions.
- Confidence scoring based on local AlphaFold pLDDT scores over pocket residues.
- RCSB Search API integration for homologous structural finding with ligand identification.
- Strict and flexible template selection algorithms featuring guardrails (minimum sequence identity, ambiguity gaps).
- Output deterministic JSON sidecar reports featuring tool versions, statistics, and pipeline metrics.

### Explicit Deferrals (Out of Scope)
- Pocket ensemble generation from multiple holo templates.
- MD relaxation and side-chain repacking functionality.
- Web/GUI frontend interfaces.
- Direct wizard interactive workflow menu injection (designed to run purely as a standalone or callable API before docking begins).
