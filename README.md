# AlphaFold Pocket Transfer & Prediction Tool (`af-pocket`)

`af-pocket` is a standalone Python CLI and library designed to bridge the gap between apo AlphaFold (AF) predicted structures and downstream molecular docking pipelines (such as `8-PDB-Prepare-Wizard`). Because AlphaFold models lack annotated binding sites, `af-pocket` autonomously defines a docking-ready grid box by either transferring a pocket from a homologous holo structure or predicting one *de novo* using P2Rank.

The output perfectly matches the schema required by the `8-PDB-Prepare-Wizard` (`excel_sites.py` / `pairlist_builder.py`), allowing you to directly inject AF targets into your existing docking workflows without any manual GUI preparation.

## Key Features

- **Two-Pass Alignment:** Mitigates the "global-alignment smears the pocket" issue. It first performs a global TM-align between the AF model and the holo template, then performs a second, localized superposition strictly on the backbone atoms of the pocket residues.
- **De Novo Prediction:** Seamlessly shells out to [P2Rank](https://github.com/rdk/p2rank) when no holo templates are available.
- **Consensus Scoring:** When both a template and a P2Rank prediction are available, it reconciles the two. If they agree (by distance or Jaccard index), it emits a highly confident `consensus` site. If they disagree, it emits both for downstream evaluation.
- **Confidence Metrics:** Preserves AlphaFold's pLDDT confidence scores, mapping them to the transferred pocket residues to warn you if a pocket sits in an unstructured/disordered region.
- **Guardrail Policies:** Employs strict sequence identity floors and separation gaps to prevent silently auto-picking poor homologous templates.
- **Rich Provenance:** Emits a deterministic sidecar JSON on every run capturing full alignment RMSDs, TM-scores, threshold configurations, and template shortlists.

## Installation

`af-pocket` requires Python 3.9+ and relies on `biotite` and `tmtools` for lightweight, PyMOL-free structural parsing and alignment.

### 1. Install via Conda (Recommended)

An `environment.yml` is provided for easy setup:

```bash
conda env create -f environment.yml
conda activate af-pocket
pip install -e .
```

### 2. Install P2Rank (Required for de novo/consensus modes)

P2Rank is an external Java application and is required if you intend to use `--mode p2rank`, `--mode consensus`, or `--mode auto`.

1. Download P2Rank from [its GitHub repository](https://github.com/rdk/p2rank).
2. Extract it to a directory on your machine.
3. Ensure you have Java (JRE 11+) installed.
4. Add the P2Rank installation directory to your system's `PATH` so the `prank` binary can be found by `af-pocket`.

```bash
export PATH="/path/to/p2rank_2.4.1:$PATH"
```

## Usage

The CLI is invoked via `af-pocket`. It has three primary subcommands: `run`, `batch`, and `search-template`.

### 1. Single Target Run (`run`)

Transfer a pocket from a specific holo PDB ID to an AlphaFold model:

```bash
af-pocket run --af path/to/AF-model.pdb --template 1ABC --mode template --out ./results
```

Run in **consensus** mode (attempts both template search and P2Rank, then reconciles):

```bash
af-pocket run --af path/to/AF-model.pdb --template auto --mode consensus --out ./results
```

Run purely via **P2Rank** (de novo):

```bash
af-pocket run --af path/to/AF-model.pdb --mode p2rank --out ./results
```

**Options:**
- `--af`: Path to the input AlphaFold PDB file.
- `--template`: A specific PDB ID (e.g., `1ABC`), a path to a local holo PDB, or `auto` to trigger an RCSB sequence search.
- `--mode`: `template`, `p2rank`, `consensus` (default), or `auto`.
- `--strict`: Forces interactive interactive confirmation of the template shortlist, mirroring the wizard's picker UX.
- `--out`: Directory to write the CSV, Excel, and JSON sidecar outputs.

### 2. Batch Processing (`batch`)

Process a manifest of multiple AF models and templates at once.

```bash
af-pocket batch --manifest targets.tsv --out ./batch_results
```
*(Note: Batch manifest structure expects columns for at least `af_path` and optionally `template_id`)*.

### 3. Template Search & Shortlist (`search-template`)

Quickly query the RCSB API for a given AlphaFold sequence and see the homologous candidates that contain drug-like ligands, without actually running the alignment.

```bash
af-pocket search-template --af path/to/AF-model.pdb --top 5
```

### 4. AlphaFold Model Assessment (`assess`)

If you want to assess raw AlphaFold model outputs (like `.json` pLDDT and PAE scores), generate interactive 3D visualizations with Py3DMol, and identify the best output models, use the `assess` tool:

```bash
# Auto-select the best model and generate 3D visualizations for a specific AF target directory
af-pocket assess --target_dir ./AF-Run-Directory --select_model best --generate_3d

# Interactively select a model from all outputs
af-pocket assess --target_dir ./AF-Run-Directory --select_model interactive

# Process an entire folder containing multiple AlphaFold target directories
af-pocket assess --target_dir ./All-AF-Runs --process_all --generate_3d
```

**Options:**
- `--target_dir`: Path to the AlphaFold output directory or base directory.
- `--output_dir`: Where to save the plots and reports.
- `--select_model`: `best` or `interactive`.
- `--generate_3d`: Produces an interactive HTML visualization.
- `--process_all`: Iterates through all nested AF outputs.

## Integration with `8-PDB-Prepare-Wizard`

The primary goal of `af-pocket` is to feed seamlessly into the `8-PDB-Prepare-Wizard` pipeline. 

When you execute `af-pocket run`, it generates two primary catalog files in your `--out` directory:
1. `*_sites.csv`
2. `*_sites.xlsx`

These files contain the exact columns required by the wizard: `pdb_id`, `selected_ligand`, `protein_display_name`, `active_site_center_x/y/z` (mapped from `center_x/y/z`), and `size_x/y/z`.

### Step-by-Step Injection

1. **Run `af-pocket`** on your AlphaFold targets to generate the sites.
2. **Move or Append the Excel Output:** You can take the generated `*_sites.xlsx` and place it in your wizard's project directory, or copy its `Summary` sheet rows directly into your master `multi_pdb_analysis.xlsx` catalog.
3. **Run the Wizard:** Execute the `8-PDB-Prepare-Wizard` as you normally would. 
   
Because `af-pocket` guarantees the data contract expected by `docking/preparation/excel_sites.py` and `pairlist_builder.py`, the wizard will recognize your AlphaFold models, read the transferred/predicted grid box centers and sizes, and successfully generate your Autodock/Vina `pairlist.csv` and `pair_intent.csv` files without failing due to missing coordinates.

## Output Files

For every target, `af-pocket` generates:

1. **`*_sites.csv`**: Raw CSV format of the docking sites.
2. **`*_sites.xlsx`**: OpenPyXL-generated workbook containing a `Summary` sheet matching the wizard's specification.
3. **`*_sidecar.json`**: A deterministic JSON report detailing the exact provenance of the run. It includes:
   - Tool versions.
   - The resolved configuration and parameters.
   - Pass-1 and Pass-2 alignment RMSDs and TM-scores.
   - P2Rank scores and ranks.
   - Mean/Min pLDDT of the pocket residues.
   - A `template_selection` block containing the RCSB shortlist, sequence identities, and the guardrail decision (`auto_picked`, `refused_ambiguous`, etc.).
   - Explicit failure reasons under `warnings` if a run was aborted (e.g., TM-score < 0.5).
