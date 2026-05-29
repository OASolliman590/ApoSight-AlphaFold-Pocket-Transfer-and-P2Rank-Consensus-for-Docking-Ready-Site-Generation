# ApoSight: AlphaFold Pocket Transfer & Prediction Tool (`aposight`)

`aposight` is a standalone Python CLI and library designed to bridge the gap between apo AlphaFold (AF) predicted structures and downstream molecular docking pipelines (such as `8-PDB-Prepare-Wizard`). Because AlphaFold models lack annotated binding sites, `aposight` autonomously defines a docking-ready grid box by either transferring a pocket from a homologous holo structure or predicting one *de novo* using P2Rank.

The output perfectly matches the schema required by the `8-PDB-Prepare-Wizard` (`excel_sites.py` / `pairlist_builder.py`), allowing you to directly inject AF targets into your existing docking workflows without any manual GUI preparation.

## Key Features

- **Two-Pass Alignment:** Mitigates the "global-alignment smears the pocket" issue. It first performs a global TM-align between the AF model and the holo template, then performs a second, localized superposition strictly on the backbone atoms of the pocket residues.
- **De Novo Prediction:** Seamlessly shells out to [P2Rank](https://github.com/rdk/p2rank) when no holo templates are available.
- **Consensus Scoring (Strong vs Weak):** When both template and P2Rank are available, `aposight` distinguishes `consensus_strong` (distance AND Jaccard agreement) from `consensus_weak` (distance OR Jaccard agreement). You can force strict AND-only behavior.
- **Confidence Metrics:** Preserves AlphaFold pLDDT metrics and supports PAE-based pocket-validity filtering so high-pLDDT but high-PAE pockets can be down-weighted.
- **Post-Transfer Clash Audit:** Reports steric clashes between transferred ligand heavy atoms and apo backbone heavy atoms (default clash cutoff 1.5 A).
- **Transferred Ligand Artifact:** In template mode, writes the transferred ligand coordinates in AF frame as `<target>_transferred_ligand.pdb` for downstream relaxation.
- **Guardrail Policies:** Employs strict sequence identity floors and separation gaps to prevent silently auto-picking poor homologous templates.
- **Rich Provenance:** Emits a deterministic sidecar JSON on every run capturing full alignment RMSDs, TM-scores, threshold configurations, and template shortlists.

## Installation

`aposight` requires Python 3.9+ and relies on `biotite` and `tmtools` for lightweight, PyMOL-free structural parsing and alignment.

### 1. Install via Conda (Recommended)

An `environment.yml` is provided for easy setup:

```bash
conda env create -f environment.yml
conda activate aposight
pip install -e .
```

### 2. Install P2Rank (Required for de novo/consensus modes)

P2Rank is an external Java application and is required if you intend to use `--mode p2rank`, `--mode consensus`, or `--mode auto`.

1. Download P2Rank from [its GitHub repository](https://github.com/rdk/p2rank).
2. Extract it to a directory on your machine.
3. Ensure you have Java (JRE 11+) installed.
4. Add the P2Rank installation directory to your system's `PATH` so the `prank` binary can be found by `aposight`.

```bash
export PATH="/path/to/p2rank_2.4.1:$PATH"
```

## Usage

The CLI is invoked via `aposight`. It has three primary subcommands: `run`, `batch`, and `search-template`.

### 1. Single Target Run (`run`)

Transfer a pocket from a specific holo PDB ID to an AlphaFold model:

```bash
aposight run --af path/to/AF-model.pdb --template 1ABC --mode template --out ./results
```

Run in **consensus** mode (attempts both template search and P2Rank, then reconciles):

```bash
aposight run --af path/to/AF-model.pdb --template auto --mode consensus --out ./results
```

Run purely via **P2Rank** (de novo):

```bash
aposight run --af path/to/AF-model.pdb --mode p2rank --out ./results
```

**Options:**
- `--af`: Path to the input AlphaFold PDB file.
- `--template`: A specific PDB ID (e.g., `1ABC`), a path to a local holo PDB, or `auto` to trigger an RCSB sequence search.
- `--mode`: `template`, `p2rank`, `consensus` (default), or `auto`.
- `--strict`: Forces interactive interactive confirmation of the template shortlist, mirroring the wizard's picker UX.
- `--min-tm-score`: TM-score gate for template transfer (default `0.7`; stricter than same-fold `0.5`).
- `--consensus-require-and`: Disable weak consensus and require distance AND Jaccard agreement.
- `--min-p2rank-probability`: Minimum P2Rank probability allowed for consensus with template transfer.
- `--p2rank-profile`: P2Rank profile passed via `-c` (default `alphafold`).
- `--pae-threshold`: Mean pocket PAE threshold used for pocket validity filtering.
- `--pae-index-map`: Optional JSON/CSV/TSV map (`residue_id,pae_index`) for non-1-based residue numbering.
- `--clash-distance`: Steric clash distance cutoff in Angstrom for post-transfer clash audit.
- `--write-transferred-ligand` / `--no-write-transferred-ligand`: Toggle writing `<target>_transferred_ligand.pdb` in template mode (default: enabled).
- `--out`: Directory to write the CSV, Excel, and JSON sidecar outputs.

### 2. Batch Processing (`batch`)

Process a manifest of multiple AF models and templates at once.

```bash
aposight batch --manifest targets.tsv --out ./batch_results
```
*(Note: Batch manifest structure expects columns for at least `af_path` and optionally `template_id`)*.

### 3. Template Search & Shortlist (`search-template`)

Quickly query the RCSB API for a given AlphaFold sequence and see the homologous candidates that contain drug-like ligands, without actually running the alignment.

```bash
aposight search-template --af path/to/AF-model.pdb --top 5
```

Use strict interactive picking:

```bash
aposight search-template --af path/to/AF-model.pdb --top 5 --strict
```

### 4. AlphaFold Model Assessment (`assess`)

If you want to assess raw AlphaFold model outputs (like `.json` pLDDT and PAE scores), generate interactive 3D visualizations with Py3DMol, and identify the best output models, use the `assess` tool:

```bash
# Auto-select the best model and generate 3D visualizations for a specific AF target directory
aposight assess --target_dir ./AF-Run-Directory --select_model best --generate_3d

# Interactively select a model from all outputs
aposight assess --target_dir ./AF-Run-Directory --select_model interactive

# Process an entire folder containing multiple AlphaFold target directories
aposight assess --target_dir ./All-AF-Runs --process_all --generate_3d
```

**Options:**
- `--target_dir`: Path to the AlphaFold output directory or base directory.
- `--output_dir`: Where to save the plots and reports.
- `--select_model`: `best` or `interactive`.
- `--generate_3d`: Produces an interactive HTML visualization.
- `--process_all`: Iterates through all nested AF outputs.

### 5. Site-Recovery Benchmark (`benchmark`)

Run in-repo center-recovery metrics on a prepared table:

```bash
aposight benchmark --input benchmark_table.csv --name pdbbind_core --out benchmark_report.json
```

Expected CSV columns:
`target_id,pred_x,pred_y,pred_z,true_x,true_y,true_z`

## Integration with `8-PDB-Prepare-Wizard`

The primary goal of `aposight` is to feed seamlessly into the `8-PDB-Prepare-Wizard` pipeline. 

When you execute `aposight run`, it generates two primary catalog files in your `--out` directory:
1. `*_sites.csv`
2. `*_sites.xlsx`

These files contain the exact columns required by the wizard: `pdb_id`, `selected_ligand`, `protein_display_name`, `active_site_center_x/y/z` (mapped from `center_x/y/z`), and `size_x/y/z`.

### Step-by-Step Injection

1. **Run `aposight`** on your AlphaFold targets to generate the sites.
2. **Move or Append the Excel Output:** You can take the generated `*_sites.xlsx` and place it in your wizard's project directory, or copy its `Summary` sheet rows directly into your master `multi_pdb_analysis.xlsx` catalog.
3. **Run the Wizard:** Execute the `8-PDB-Prepare-Wizard` as you normally would. 
   
Because `aposight` guarantees the data contract expected by `docking/preparation/excel_sites.py` and `pairlist_builder.py`, the wizard will recognize your AlphaFold models, read the transferred/predicted grid box centers and sizes, and successfully generate your Autodock/Vina `pairlist.csv` and `pair_intent.csv` files without failing due to missing coordinates.

## Output Files

For every target, `aposight` generates:

1. **`*_sites.csv`**: Raw CSV format of the docking sites.
2. **`*_sites.xlsx`**: OpenPyXL-generated workbook containing a `Summary` sheet matching the wizard's specification.
3. **`*_sidecar.json`**: A deterministic JSON report detailing the exact provenance of the run. It includes:
   - Tool versions.
   - The resolved configuration and parameters.
   - Pass-1 and Pass-2 alignment RMSDs and TM-scores.
   - P2Rank scores and ranks.
   - Mean/Min pLDDT and optional mean/max PAE of the pocket residues.
   - Consensus strength (`strong`, `weak`, or `none`) and P2Rank score/probability when applicable.
   - Post-transfer steric clash metrics (`clash_count`, `min_clash_distance`, `has_steric_clash`).
   - A `template_selection` block containing the RCSB shortlist, sequence identities, and the guardrail decision (`auto_picked`, `refused_ambiguous`, etc.).
   - Explicit failure reasons under `warnings` if a run was aborted (e.g., TM-score < 0.7).
4. **`*_transferred_ligand.pdb`** *(template mode, default on)*: The ligand coordinates after two-pass alignment into the AF frame. This file is intended for induced-fit pre-relaxation (for example OpenMM restrained EM on NMRbox).

## Methodological Defaults (Reviewer-Facing)

- **Pocket residue definition (template mode):** Any amino-acid residue with at least one **heavy atom** within **5.0 A** of any ligand heavy atom.
- **Template ligand auto-selection rule:** Exclude common solvent/additive/ion CCDs (for example `HOH`, `GOL`, `EDO`, `SO4`) and prefer non-blocklisted ligands with at least 8 heavy atoms; fallback is the largest remaining non-solvent hetero residue.
- **Docking box construction:** Ligand centroid for center + axis-aligned bounding box + symmetric 8 A padding per side, with minimum 16 A edge length.
- **Alignment gate:** Default `min_tm_score=0.7` for transfer acceptance; configurable when exploratory use needs a looser gate.
- **Consensus interpretation:** `consensus_strong` is suitable for high-confidence automation. `consensus_weak` is a useful hint but should be treated as lower-confidence evidence.

## Benchmarking Status

Empirical benchmark execution is now supported in-repo via the `aposight benchmark` command (or the helper script at `examples/site_recovery_benchmark.py`) on prepared benchmark tables.

Note: benchmark datasets such as PDBbind have redistribution/licensing constraints, so this repository ships the benchmark runner and reporting path, not bundled proprietary benchmark structure files.

A helper script is included at `examples/site_recovery_benchmark.py` for computing these recovery metrics from a prepared CSV table.

## Optional Pre-Docking Relaxation (OpenMM)

For clash-heavy transferred complexes, run a short restrained minimization before docking:

```bash
python examples/relax_for_docking.py \
  --protein results/Target_relaxed_rank_001_alphafold2_model_3_seed_000.pdb \
  --ligand  results/Target_relaxed_rank_001_alphafold2_model_3_seed_000_transferred_ligand.pdb \
  --out     results/Target_relaxed_for_docking.pdb \
  --max-iterations 500 \
  --platform CUDA
```

The script:
- restrains protein backbone (`N`, `CA`, `C`),
- leaves side chains free,
- represents ligand heavy atoms as frozen repulsive dummy spheres,
- writes a relaxed protein PDB for re-running `aposight`.

### NMRbox Shortcut Pattern

```bash
# local
nmrwrap push myproj target.pdb target_transferred_ligand.pdb examples/relax_for_docking.py
nmrwrap submit myproj --gpus 1 --memory 8G --script \
  "python3.8 relax_for_docking.py --protein target.pdb --ligand target_transferred_ligand.pdb --out target_relaxed.pdb --platform CUDA --max-iterations 500"
nmrwrap pull myproj target_relaxed.pdb

# local rerun
aposight run --af target_relaxed.pdb --template auto --mode consensus --strict --out ./results_relaxed
```

### One-Command NMRbox Wrapper

For repeated use, run the wrapper:

```bash
python examples/nmrwrap_relax.py \
  --project myproj \
  --protein ./results/target.pdb \
  --ligand  ./results/target_transferred_ligand.pdb \
  --pull \
  --local-out ./results/target_relaxed.pdb
```

Useful flags:
- `--dry-run`: print commands only
- `--pull-retries` / `--pull-interval`: control pull polling behavior
- `--gpus`, `--memory`, `--platform`: tune NMRbox/OpenMM resources
