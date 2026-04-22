#!/usr/bin/env python3
"""
AlphaFold Model Assessment & Visualization Suite
=================================================
A comprehensive tool for parsing, assessing, and visualizing AlphaFold
prediction results for publication-quality output.

Supports ColabFold / AlphaFold2 outputs including:
  - pLDDT per-residue confidence scores
  - PAE (Predicted Aligned Error) matrices
  - Ranking scores (pTM, ipTM, etc.)
  - PDB structures (unrelaxed and relaxed)

Author:  Bioinformatics Pipeline
Date:    2026-04-09
Version: 1.0.0
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import logging
import os
import re
import sys
import textwrap
import warnings
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# Matplotlib configuration for publication-quality output
import matplotlib
matplotlib.use("Agg")  # Non-interactive backend
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from matplotlib.collections import LineCollection

# Optional: seaborn for enhanced aesthetics
try:
    import seaborn as sns
    HAS_SEABORN = True
    sns.set_theme(style="whitegrid", font="DejaVu Sans")
except ImportError:
    HAS_SEABORN = False

# Optional: tqdm for progress bars
try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

# Optional: py3Dmol for interactive 3D visualization
try:
    import py3Dmol
    HAS_PY3DMOL = True
except ImportError:
    HAS_PY3DMOL = False

# Suppress non-critical warnings
warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib")
warnings.filterwarnings("ignore", category=FutureWarning)

# ---------------------------------------------------------------------------
# Logging configuration
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("AlphaFoldAssess")

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
PUBLICATION_DPI = 300
FIGURE_FORMATS = ("png", "pdf")

# pLDDT confidence thresholds (per AlphaFold documentation)
PLDDT_THRESHOLDS = {
    "very_high": 90.0,
    "confident": 70.0,
    "low": 50.0,
}

PLDDT_COLORS = {
    "very_high": "#0053D6",  # blue  (>90)
    "confident":  "#6CB35A",  # green (70-90)
    "low":        "#FFDB13",  # yellow (50-70)
    "very_low":   "#FF7D45",  # orange (<50)
}

# PAE colormap
PAE_CMAP = "viridis_r"

# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class ModelMetrics:
    """Container for all metrics of a single AlphaFold model."""
    rank: int
    model_name: str          # e.g. "alphafold2_ptm_model_5_seed_000"
    pdb_path: str
    scores_path: str
    plddt_per_residue: List[float] = field(default_factory=list)
    plddt_mean: float = 0.0
    plddt_median: float = 0.0
    plddt_std: float = 0.0
    plddt_min: float = 0.0
    plddt_max: float = 0.0
    plddt_confident_frac: float = 0.0   # fraction >= 70
    plddt_very_high_frac: float = 0.0   # fraction >= 90
    pae_matrix: Optional[np.ndarray] = None
    pae_mean: float = 0.0
    pae_median: float = 0.0
    pae_max: float = 0.0
    max_pae: float = 0.0
    num_residues: int = 0
    ptm: Optional[float] = None
    iptm: Optional[float] = None
    ranking_confidence: Optional[float] = None
    extra_scores: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Serialize to dictionary for CSV/JSON export."""
        d = {
            "rank": self.rank,
            "model_name": self.model_name,
            "pdb_path": self.pdb_path,
            "num_residues": self.num_residues,
            "plddt_mean": round(self.plddt_mean, 2),
            "plddt_median": round(self.plddt_median, 2),
            "plddt_std": round(self.plddt_std, 2),
            "plddt_min": round(self.plddt_min, 2),
            "plddt_max": round(self.plddt_max, 2),
            "plddt_confident_frac": round(self.plddt_confident_frac, 4),
            "plddt_very_high_frac": round(self.plddt_very_high_frac, 4),
            "pae_mean": round(self.pae_mean, 2),
            "pae_median": round(self.pae_median, 2),
            "pae_max": round(self.pae_max, 2),
            "max_pae": round(self.max_pae, 2),
        }
        if self.ptm is not None:
            d["ptm"] = round(self.ptm, 4)
        if self.iptm is not None:
            d["iptm"] = round(self.iptm, 4)
        if self.ranking_confidence is not None:
            d["ranking_confidence"] = round(self.ranking_confidence, 4)
        d.update({f"extra_{k}": v for k, v in self.extra_scores.items()})
        return d


@dataclass
class AssessmentResults:
    """Top-level container for all assessment results."""
    target_name: str
    target_dir: Path
    models: List[ModelMetrics] = field(default_factory=list)
    sequence: str = ""
    config: Dict[str, Any] = field(default_factory=dict)
    timestamp: str = ""

# ---------------------------------------------------------------------------
# File discovery
# ---------------------------------------------------------------------------

def _progress_iter(items, desc: str = ""):
    """Wrap iterable with tqdm if available."""
    if HAS_TQDM:
        return tqdm(items, desc=desc, leave=False)
    return items


def discover_models(target_dir: Path) -> Tuple[Path, List[str]]:
    """
    Discover PDB and scores files in the target directory.

    Returns:
        Tuple of (prefix, list_of_rank_strings).
        e.g. ("MURA__3b4d1", ["001", "002", ...])
    """
    target_dir = Path(target_dir)
    if not target_dir.is_dir():
        raise FileNotFoundError(f"Target directory not found: {target_dir}")

    # Find scores JSON files to extract naming pattern
    score_files = sorted(target_dir.glob("*_scores_rank_*.json"))
    if not score_files:
        raise FileNotFoundError(
            f"No scores JSON files found in {target_dir}. "
            "Expected pattern: *_scores_rank_*.json"
        )

    # Extract prefix from first file
    first_file = score_files[0].name
    # Pattern: {prefix}_scores_rank_{NNN}_{model_info}.json
    match = re.match(r"^(.+?)_scores_rank_\d+_(.+)$", first_file)
    if not match:
        raise ValueError(f"Cannot parse filename pattern from: {first_file}")

    prefix = match.group(1)

    # Collect all rank identifiers
    ranks = []
    for sf in score_files:
        m = re.search(r"_scores_rank_(\d+)_", sf.name)
        if m:
            ranks.append(m.group(1))
    ranks = sorted(set(ranks))

    logger.info(f"Discovered {len(ranks)} models with prefix '{prefix}'")
    return Path(target_dir), prefix, ranks


def _find_file(target_dir: Path, pattern: str) -> Optional[Path]:
    """Find first file matching glob pattern in target_dir."""
    matches = list(target_dir.glob(pattern))
    return matches[0] if matches else None


# ---------------------------------------------------------------------------
# File parsing
# ---------------------------------------------------------------------------

def parse_scores_json(filepath: Path) -> Dict[str, Any]:
    """Parse an AlphaFold scores JSON file."""
    with open(filepath, "r") as fh:
        return json.load(fh)


def parse_pae_json(filepath: Path) -> Dict[str, Any]:
    """Parse the predicted aligned error JSON file."""
    with open(filepath, "r") as fh:
        return json.load(fh)


def parse_pdb_num_residues(filepath: Path) -> int:
    """Count the number of residues from ATOM records in a PDB file."""
    residues = set()
    with open(filepath, "r") as fh:
        for line in fh:
            if line.startswith("ATOM"):
                resname = line[17:20].strip()
                resseq = line[22:26].strip()
                icode = line[26].strip()
                residues.add((resname, resseq, icode))
    return len(residues)


def extract_model_info_from_filename(filename: str) -> Dict[str, str]:
    """Extract model type and seed from filename."""
    # e.g. MURA__3b4d1_scores_rank_001_alphafold2_ptm_model_5_seed_000.json
    m = re.search(r"_(alphafold[23]_\w+_model_\d+_seed_\d+)", filename)
    if m:
        return {"model_name": m.group(1)}
    return {"model_name": filename}


# ---------------------------------------------------------------------------
# Core assessment
# ---------------------------------------------------------------------------

def assess_single_model(
    rank_str: str,
    prefix: str,
    target_dir: Path,
    pae_data: Optional[Dict[str, Any]] = None,
) -> Optional[ModelMetrics]:
    """
    Assess a single model by rank string.

    Args:
        rank_str: e.g. "001"
        prefix: e.g. "MURA__3b4d1"
        target_dir: path to the target directory
        pae_data: pre-loaded PAE JSON data (shared across models)

    Returns:
        ModelMetrics instance or None if files are missing.
    """
    # Find scores file
    scores_pattern = f"{prefix}_scores_rank_{rank_str}_*.json"
    scores_files = list(target_dir.glob(scores_pattern))
    if not scores_files:
        logger.warning(f"No scores file found for rank {rank_str}")
        return None

    scores_file = scores_files[0]
    model_info = extract_model_info_from_filename(scores_file.name)
    model_name = model_info["model_name"]

    # Find PDB file
    pdb_pattern = f"{prefix}_*_rank_{rank_str}_*.pdb"
    pdb_files = list(target_dir.glob(pdb_pattern))
    pdb_path = str(pdb_files[0]) if pdb_files else ""

    if not pdb_path:
        logger.warning(f"No PDB file found for rank {rank_str}")
        return None

    # Parse scores
    try:
        scores = parse_scores_json(scores_file)
    except (json.JSONDecodeError, IOError) as exc:
        logger.error(f"Failed to parse {scores_file}: {exc}")
        return None

    # Build metrics
    metrics = ModelMetrics(
        rank=int(rank_str),
        model_name=model_name,
        pdb_path=pdb_path,
        scores_path=str(scores_file),
    )

    # pLDDT scores
    plddt = scores.get("plddt", [])
    if plddt:
        arr = np.array(plddt, dtype=float)
        metrics.plddt_per_residue = plddt
        metrics.plddt_mean = float(np.mean(arr))
        metrics.plddt_median = float(np.median(arr))
        metrics.plddt_std = float(np.std(arr))
        metrics.plddt_min = float(np.min(arr))
        metrics.plddt_max = float(np.max(arr))
        metrics.plddt_confident_frac = float(np.mean(arr >= PLDDT_THRESHOLDS["confident"]))
        metrics.plddt_very_high_frac = float(np.mean(arr >= PLDDT_THRESHOLDS["very_high"]))

    # max_pae from scores
    metrics.max_pae = float(scores.get("max_pae", 0.0))

    # PAE matrix (from scores file if present)
    pae_in_scores = scores.get("pae", None)
    if pae_in_scores:
        pae_arr = np.array(pae_in_scores, dtype=float)
        metrics.pae_matrix = pae_arr
        # Only use upper triangle + diagonal for statistics
        mask = np.triu(np.ones_like(pae_arr, dtype=bool))
        metrics.pae_mean = float(np.mean(pae_arr[mask]))
        metrics.pae_median = float(np.median(pae_arr[mask]))
        metrics.pae_max = float(np.max(pae_arr[mask]))
    elif pae_data is not None:
        # Use shared PAE data (rank 1 PAE is used as representative)
        pae_arr = np.array(pae_data.get("predicted_aligned_error", []), dtype=float)
        if pae_arr.size > 0:
            metrics.pae_matrix = pae_arr
            mask = np.triu(np.ones_like(pae_arr, dtype=bool))
            metrics.pae_mean = float(np.mean(pae_arr[mask]))
            metrics.pae_median = float(np.median(pae_arr[mask]))
            metrics.pae_max = float(np.max(pae_arr[mask]))

    # Number of residues
    if plddt:
        metrics.num_residues = len(plddt)
    elif pdb_path:
        try:
            metrics.num_residues = parse_pdb_num_residues(Path(pdb_path))
        except Exception:
            metrics.num_residues = 0

    # Additional ranking scores
    for key in ("ptm", "iptm", "ranking_confidence", "predicted_tm_score",
                "predicted_aligned_error", "plddt"):
        if key in scores and key not in ("plddt", "pae"):
            val = scores[key]
            if isinstance(val, (int, float)):
                setattr(metrics, key if key != "predicted_tm_score" else "ptm",
                        float(val))
                if key == "ptm" or key == "predicted_tm_score":
                    metrics.ptm = float(val)
            # ipTM might be named "iptm" or "predicted_aligned_error"
            if key == "iptm":
                metrics.iptm = float(val)

    # Also check for 'ranking_confidence' field
    if "ranking_confidence" in scores:
        metrics.ranking_confidence = float(scores["ranking_confidence"])

    # Store any remaining numeric scores as extras
    known_keys = {"plddt", "pae", "max_pae", "ptm", "iptm", "ranking_confidence",
                  "predicted_tm_score"}
    for k, v in scores.items():
        if k not in known_keys and isinstance(v, (int, float)):
            metrics.extra_scores[k] = v

    return metrics


def load_shared_pae_data(target_dir: Path, prefix: str) -> Optional[Dict[str, Any]]:
    """Load PAE data from the shared predicted_aligned_error JSON file."""
    # Try common patterns
    for pattern in [
        f"{prefix}_predicted_aligned_error_v1.json",
        f"{prefix}_predicted_aligned_error.json",
        f"{prefix}_pae.json",
    ]:
        pae_file = _find_file(target_dir, pattern)
        if pae_file:
            try:
                return parse_pae_json(pae_file)
            except (json.JSONDecodeError, IOError) as exc:
                logger.warning(f"Failed to parse PAE file {pae_file}: {exc}")
    return None


def load_sequence(target_dir: Path, prefix: str) -> str:
    """Load sequence from CSV file if available."""
    csv_file = _find_file(target_dir, f"{prefix}.csv")
    if csv_file:
        try:
            with open(csv_file, "r") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    return row.get("sequence", "")
        except Exception as exc:
            logger.warning(f"Failed to parse CSV {csv_file}: {exc}")

    # Try config for MSA info
    config_file = _find_file(target_dir, "config.json")
    if config_file:
        try:
            with open(config_file, "r") as fh:
                cfg = json.load(fh)
                # Sequence might be embedded in some configs
                return ""
        except Exception:
            pass
    return ""


def load_config(target_dir: Path) -> Dict[str, Any]:
    """Load configuration JSON if available."""
    config_file = _find_file(target_dir, "config.json")
    if config_file:
        try:
            with open(config_file, "r") as fh:
                return json.load(fh)
        except (json.JSONDecodeError, IOError) as exc:
            logger.warning(f"Failed to parse config: {exc}")
    return {}


def assess_all_models(
    target_dir: Path,
    prefix: str,
    ranks: List[str],
) -> AssessmentResults:
    """
    Run full assessment on all models in a target directory.

    Args:
        target_dir: path to target directory
        prefix: filename prefix
        ranks: list of rank strings (e.g. ["001", "002", ...])
    """
    logger.info(f"Assessing {len(ranks)} models for '{prefix}'...")

    # Load shared data
    pae_data = load_shared_pae_data(target_dir, prefix)
    sequence = load_sequence(target_dir, prefix)
    config = load_config(target_dir)

    results = AssessmentResults(
        target_name=prefix,
        target_dir=target_dir,
        sequence=sequence,
        config=config,
        timestamp=datetime.now().isoformat(),
    )

    for rank_str in _progress_iter(ranks, desc="Assessing models"):
        metrics = assess_single_model(rank_str, prefix, target_dir, pae_data)
        if metrics is not None:
            results.models.append(metrics)

    # Sort by rank
    results.models.sort(key=lambda m: m.rank)
    logger.info(f"Successfully assessed {len(results.models)} models")
    return results


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------

def _setup_publication_style():
    """Apply publication-quality matplotlib style."""
    plt.rcParams.update({
        "figure.dpi": PUBLICATION_DPI,
        "savefig.dpi": PUBLICATION_DPI,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.linewidth": 1.0,
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "figure.titlesize": 13,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def plot_plddt_per_residue(
    metrics: ModelMetrics,
    output_dir: Path,
    target_name: str,
) -> Path:
    """
    Plot per-residue pLDDT scores with confidence coloring.

    Returns:
        Path to the saved figure.
    """
    _setup_publication_style()
    fig, ax = plt.subplots(figsize=(12, 4))

    x = np.arange(1, len(metrics.plddt_per_residue) + 1)
    y = np.array(metrics.plddt_per_residue, dtype=float)

    # Color each point by confidence
    colors = []
    for val in y:
        if val >= PLDDT_THRESHOLDS["very_high"]:
            colors.append(PLDDT_COLORS["very_high"])
        elif val >= PLDDT_THRESHOLDS["confident"]:
            colors.append(PLDDT_COLORS["confident"])
        elif val >= PLDDT_THRESHOLDS["low"]:
            colors.append(PLDDT_COLORS["low"])
        else:
            colors.append(PLDDT_COLORS["very_low"])

    # Bar chart
    ax.bar(x, y, color=colors, width=1.0, edgecolor="none", alpha=0.85)

    # Reference lines
    ax.axhline(y=90, color=PLDDT_COLORS["very_high"], linestyle="--",
               linewidth=0.8, alpha=0.7, label="Very high (90)")
    ax.axhline(y=70, color=PLDDT_COLORS["confident"], linestyle="--",
               linewidth=0.8, alpha=0.7, label="Confident (70)")
    ax.axhline(y=50, color=PLDDT_COLORS["low"], linestyle="--",
               linewidth=0.8, alpha=0.7, label="Low (50)")

    # Mean line
    ax.axhline(y=metrics.plddt_mean, color="red", linestyle="-",
               linewidth=1.2, alpha=0.8,
               label=f"Mean = {metrics.plddt_mean:.1f}")

    ax.set_xlabel("Residue Number", fontweight="bold")
    ax.set_ylabel("pLDDT Score", fontweight="bold")
    ax.set_title(f"{target_name} — Per-Residue pLDDT Confidence\n"
                 f"Model: {metrics.model_name}  |  "
                 f"Mean pLDDT: {metrics.plddt_mean:.1f}  |  "
                 f"Residues: {metrics.num_residues}",
                 fontweight="bold")
    ax.set_xlim(0, len(x) + 1)
    ax.set_ylim(0, 105)
    ax.legend(loc="lower left", framealpha=0.9)
    ax.grid(axis="y", alpha=0.3)

    plt.tight_layout()

    out_path = output_dir / f"{target_name}_plddt_rank_{metrics.rank:03d}.png"
    fig.savefig(out_path, dpi=PUBLICATION_DPI, bbox_inches="tight")
    plt.close(fig)

    # Also save PDF
    pdf_path = output_dir / f"{target_name}_plddt_rank_{metrics.rank:03d}.pdf"
    fig.savefig(pdf_path, bbox_inches="tight")

    logger.info(f"Saved pLDDT plot: {out_path}")
    return out_path


def plot_pae_heatmap(
    metrics: ModelMetrics,
    output_dir: Path,
    target_name: str,
) -> Path:
    """
    Plot PAE matrix as a heatmap.

    Returns:
        Path to the saved figure.
    """
    if metrics.pae_matrix is None or metrics.pae_matrix.size == 0:
        logger.warning(f"No PAE matrix for rank {metrics.rank}")
        return None

    _setup_publication_style()
    pae = metrics.pae_matrix
    n = pae.shape[0]

    # Determine max value for color scale
    vmax = max(metrics.max_pae, np.max(pae))

    fig, ax = plt.subplots(figsize=(7, 6))

    im = ax.imshow(pae, cmap=PAE_CMAP, vmin=0, vmax=vmax,
                   aspect="equal", interpolation="nearest")

    ax.set_xlabel("Residue Number", fontweight="bold")
    ax.set_ylabel("Residue Number", fontweight="bold")
    ax.set_title(f"{target_name} — Predicted Aligned Error (PAE)\n"
                 f"Model: {metrics.model_name}  |  "
                 f"Mean PAE: {metrics.pae_mean:.1f} Å  |  "
                 f"Max PAE: {metrics.pae_max:.1f} Å",
                 fontweight="bold")

    # Colorbar
    cbar = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label("PAE (Å)", fontweight="bold")

    # Add residue number ticks (sparse for large proteins)
    if n > 100:
        tick_interval = 50
    elif n > 50:
        tick_interval = 25
    else:
        tick_interval = 10

    ticks = list(range(0, n, tick_interval))
    if ticks[-1] != n - 1:
        ticks.append(n - 1)
    tick_labels = [str(t + 1) for t in ticks]
    ax.set_xticks(ticks)
    ax.set_xticklabels(tick_labels)
    ax.set_yticks(ticks)
    ax.set_yticklabels(tick_labels)

    plt.tight_layout()

    out_path = output_dir / f"{target_name}_pae_rank_{metrics.rank:03d}.png"
    fig.savefig(out_path, dpi=PUBLICATION_DPI, bbox_inches="tight")
    plt.close(fig)

    pdf_path = output_dir / f"{target_name}_pae_rank_{metrics.rank:03d}.pdf"
    fig.savefig(pdf_path, bbox_inches="tight")

    logger.info(f"Saved PAE heatmap: {out_path}")
    return out_path


def plot_multi_model_comparison(
    results: AssessmentResults,
    output_dir: Path,
    top_n: int = 10,
) -> Path:
    """
    Create a multi-model comparison figure with pLDDT and PAE side by side.

    Returns:
        Path to the saved figure.
    """
    _setup_publication_style()
    models = results.models[:top_n]
    n_models = len(models)

    if n_models == 0:
        return None

    fig = plt.figure(figsize=(14, 4 + n_models * 1.5))
    gs = GridSpec(n_models, 2, width_ratios=[3, 2],
                  hspace=0.4, wspace=0.3)

    for i, m in enumerate(models):
        # Left: pLDDT line plot
        ax1 = fig.add_subplot(gs[i, 0])
        if m.plddt_per_residue:
            x = np.arange(1, len(m.plddt_per_residue) + 1)
            y = np.array(m.plddt_per_residue, dtype=float)

            # Smooth line
            ax1.plot(x, y, linewidth=0.8, color="#1f77b4", alpha=0.7)
            # Rolling average
            if len(y) > 10:
                window = min(21, len(y) // 5)
                if window % 2 == 0:
                    window += 1
                y_smooth = np.convolve(y, np.ones(window)/window, mode="same")
                ax1.plot(x, y_smooth, linewidth=1.5, color="#d62728", alpha=0.9)

            ax1.axhline(y=70, color="gray", linestyle="--",
                        linewidth=0.5, alpha=0.5)
            ax1.axhline(y=m.plddt_mean, color="#d62728", linestyle="-",
                        linewidth=0.8, alpha=0.6)
            ax1.set_ylabel("pLDDT")
            ax1.set_title(f"Rank {m.rank}: {m.model_name}  "
                          f"(mean={m.plddt_mean:.1f})",
                          fontsize=9)
            ax1.set_xlim(0, len(x) + 1)
            ax1.set_ylim(0, 105)
            ax1.grid(axis="y", alpha=0.2)
            if i < n_models - 1:
                ax1.set_xticklabels([])
            else:
                ax1.set_xlabel("Residue")

        # Right: PAE mini heatmap
        ax2 = fig.add_subplot(gs[i, 1])
        if m.pae_matrix is not None and m.pae_matrix.size > 0:
            pae = m.pae_matrix
            vmax = max(m.max_pae, np.max(pae))
            im = ax2.imshow(pae, cmap=PAE_CMAP, vmin=0, vmax=vmax,
                            aspect="equal", interpolation="nearest")
            ax2.set_title(f"PAE (mean={m.pae_mean:.1f})", fontsize=9)
            # Remove ticks for compactness
            ax2.set_xticks([])
            ax2.set_yticks([])

    fig.suptitle(f"{results.target_name} — Top {n_models} Model Comparison",
                 fontsize=13, fontweight="bold", y=0.98)

    out_path = output_dir / f"{results.target_name}_multi_model_comparison.png"
    fig.savefig(out_path, dpi=PUBLICATION_DPI, bbox_inches="tight")
    plt.close(fig)

    pdf_path = output_dir / f"{results.target_name}_multi_model_comparison.pdf"
    fig.savefig(pdf_path, bbox_inches="tight")

    logger.info(f"Saved multi-model comparison: {out_path}")
    return out_path


def plot_summary_dashboard(
    results: AssessmentResults,
    output_dir: Path,
) -> Path:
    """
    Create a comprehensive dashboard combining all key metrics.

    Returns:
        Path to the saved figure.
    """
    _setup_publication_style()
    models = results.models
    if not models:
        return None

    n = len(models)
    fig = plt.figure(figsize=(16, 10))
    gs = GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.3)

    # ---- Panel A: pLDDT mean across models (bar chart) ----
    ax_a = fig.add_subplot(gs[0, 0])
    ranks = [m.rank for m in models]
    plddt_means = [m.plddt_mean for m in models]
    colors_bar = []
    for val in plddt_means:
        if val >= 90:
            colors_bar.append(PLDDT_COLORS["very_high"])
        elif val >= 70:
            colors_bar.append(PLDDT_COLORS["confident"])
        elif val >= 50:
            colors_bar.append(PLDDT_COLORS["low"])
        else:
            colors_bar.append(PLDDT_COLORS["very_low"])

    bars = ax_a.bar(ranks, plddt_means, color=colors_bar,
                    edgecolor="gray", linewidth=0.5, alpha=0.85)
    ax_a.axhline(y=70, color=PLDDT_COLORS["confident"],
                 linestyle="--", linewidth=0.8, alpha=0.7)
    ax_a.axhline(y=90, color=PLDDT_COLORS["very_high"],
                 linestyle="--", linewidth=0.8, alpha=0.7)
    ax_a.set_xlabel("Model Rank")
    ax_a.set_ylabel("Mean pLDDT")
    ax_a.set_title("A. Mean pLDDT per Model")
    ax_a.set_xticks(ranks)
    ax_a.grid(axis="y", alpha=0.3)

    # Add value labels on bars
    for bar, val in zip(bars, plddt_means):
        ax_a.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                  f"{val:.1f}", ha="center", va="bottom", fontsize=7)

    # ---- Panel B: PAE mean across models ----
    ax_b = fig.add_subplot(gs[0, 1])
    pae_means = [m.pae_mean for m in models]
    ax_b.bar(ranks, pae_means, color="#2ca02c",
             edgecolor="gray", linewidth=0.5, alpha=0.85)
    ax_b.set_xlabel("Model Rank")
    ax_b.set_ylabel("Mean PAE (Å)")
    ax_b.set_title("B. Mean PAE per Model")
    ax_b.set_xticks(ranks)
    ax_b.grid(axis="y", alpha=0.3)

    for rank_val, val in zip(ranks, pae_means):
        ax_b.text(rank_val, val + 0.1, f"{val:.1f}",
                  ha="center", va="bottom", fontsize=7)

    # ---- Panel C: pLDDT distribution (boxplot or violin) ----
    ax_c = fig.add_subplot(gs[0, 2])
    plddt_data = []
    plddt_labels = []
    for m in models[:10]:  # Top 10 for readability
        if m.plddt_per_residue:
            plddt_data.append(m.plddt_per_residue)
            plddt_labels.append(str(m.rank))

    if plddt_data:
        bp = ax_c.boxplot(plddt_data, tick_labels=plddt_labels,
                          patch_artist=True, showfliers=False,
                          widths=0.6)
        for patch, val in zip(bp["boxes"], plddt_means[:len(plddt_data)]):
            if val >= 90:
                patch.set_facecolor(PLDDT_COLORS["very_high"])
            elif val >= 70:
                patch.set_facecolor(PLDDT_COLORS["confident"])
            elif val >= 50:
                patch.set_facecolor(PLDDT_COLORS["low"])
            else:
                patch.set_facecolor(PLDDT_COLORS["very_low"])
            patch.set_alpha(0.7)
        ax_c.axhline(y=70, color="gray", linestyle="--",
                     linewidth=0.5, alpha=0.5)
        ax_c.axhline(y=90, color="gray", linestyle=":",
                     linewidth=0.5, alpha=0.5)
        ax_c.set_xlabel("Model Rank")
        ax_c.set_ylabel("pLDDT")
        ax_c.set_title("C. pLDDT Distribution (Top 10)")
        ax_c.grid(axis="y", alpha=0.3)

    # ---- Panel D: Confident residue fraction ----
    ax_d = fig.add_subplot(gs[1, 0])
    confident_fracs = [m.plddt_confident_frac for m in models]
    very_high_fracs = [m.plddt_very_high_frac for m in models]
    x_pos = np.arange(n)
    width = 0.35
    ax_d.bar(x_pos - width/2, confident_fracs, width,
             label="pLDDT >= 70", color=PLDDT_COLORS["confident"],
             edgecolor="gray", linewidth=0.5, alpha=0.85)
    ax_d.bar(x_pos + width/2, very_high_fracs, width,
             label="pLDDT >= 90", color=PLDDT_COLORS["very_high"],
             edgecolor="gray", linewidth=0.5, alpha=0.85)
    ax_d.set_xlabel("Model Rank")
    ax_d.set_ylabel("Fraction of Residues")
    ax_d.set_title("D. High-Confidence Residue Fraction")
    ax_d.set_xticks(x_pos)
    ax_d.set_xticklabels(ranks)
    ax_d.legend(fontsize=8)
    ax_d.set_ylim(0, 1.05)
    ax_d.grid(axis="y", alpha=0.3)

    # ---- Panel E: PAE matrix of best model ----
    ax_e = fig.add_subplot(gs[1, 1])
    best = models[0] if models else None
    if best and best.pae_matrix is not None and best.pae_matrix.size > 0:
        pae = best.pae_matrix
        vmax = max(best.max_pae, np.max(pae))
        im = ax_e.imshow(pae, cmap=PAE_CMAP, vmin=0, vmax=vmax,
                         aspect="equal", interpolation="nearest")
        ax_e.set_title(f"E. PAE Matrix — Best Model (Rank {best.rank})")
        ax_e.set_xlabel("Residue")
        ax_e.set_ylabel("Residue")
        fig.colorbar(im, ax=ax_e, shrink=0.8, label="PAE (Å)")

    # ---- Panel F: Ranking summary table ----
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.axis("off")

    table_data = []
    for m in models[:10]:
        row = [
            f"#{m.rank}",
            f"{m.plddt_mean:.1f}",
            f"{m.pae_mean:.1f}",
            f"{m.plddt_confident_frac*100:.0f}%",
        ]
        if m.ptm is not None:
            row.append(f"{m.ptm:.3f}")
        else:
            row.append("N/A")
        table_data.append(row)

    headers = ["Rank", "pLDDT", "PAE", "Conf%", "pTM"]
    table = ax_f.table(
        cellText=table_data,
        colLabels=headers,
        loc="center",
        cellLoc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1.0, 1.4)

    # Color header
    for j, _ in enumerate(headers):
        table[0, j].set_facecolor("#1f77b4")
        table[0, j].set_text_props(color="white", fontweight="bold")

    # Color best model row
    if table_data:
        for j in range(len(headers)):
            table[1, j].set_facecolor("#d4edda")

    ax_f.set_title("F. Top Models Summary", fontweight="bold")

    fig.suptitle(
        f"{results.target_name} — AlphaFold Model Assessment Dashboard\n"
        f"Total Models: {n}  |  Sequence Length: {results.models[0].num_residues if results.models else 'N/A'}  |  "
        f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        fontsize=14, fontweight="bold", y=0.98,
    )

    out_path = output_dir / f"{results.target_name}_dashboard.png"
    fig.savefig(out_path, dpi=PUBLICATION_DPI, bbox_inches="tight")
    plt.close(fig)

    pdf_path = output_dir / f"{results.target_name}_dashboard.pdf"
    fig.savefig(pdf_path, bbox_inches="tight")

    logger.info(f"Saved summary dashboard: {out_path}")
    return out_path


def plot_coverage_analysis(
    results: AssessmentResults,
    output_dir: Path,
) -> Path:
    """
    Plot coverage analysis: per-residue confidence across all top models.

    Returns:
        Path to the saved figure.
    """
    _setup_publication_style()
    models = results.models[:10]  # Top 10

    if not models or not models[0].plddt_per_residue:
        return None

    n_res = len(models[0].plddt_per_residue)
    fig, axes = plt.subplots(2, 1, figsize=(14, 7),
                             gridspec_kw={"height_ratios": [2, 1]})

    # Top panel: overlay pLDDT for top models
    ax1 = axes[0]
    cmap = plt.cm.viridis
    for i, m in enumerate(models[:5]):
        if m.plddt_per_residue:
            x = np.arange(1, n_res + 1)
            y = np.array(m.plddt_per_residue, dtype=float)
            alpha = 0.6 - i * 0.08
            ax1.plot(x, y, linewidth=0.8, alpha=alpha,
                     color=cmap(i / 4),
                     label=f"Rank {m.rank} (mean={m.plddt_mean:.1f})")

    ax1.axhline(y=70, color="red", linestyle="--",
                linewidth=0.8, alpha=0.5, label="Threshold (70)")
    ax1.axhline(y=90, color="blue", linestyle="--",
                linewidth=0.8, alpha=0.5, label="Threshold (90)")
    ax1.set_xlabel("Residue Number")
    ax1.set_ylabel("pLDDT")
    ax1.set_title("Per-Residue pLDDT Across Top 5 Models")
    ax1.set_xlim(0, n_res + 1)
    ax1.set_ylim(0, 105)
    ax1.legend(loc="lower left", fontsize=8, framealpha=0.9)
    ax1.grid(axis="y", alpha=0.2)

    # Bottom panel: min pLDDT across models per residue
    ax2 = axes[1]
    all_plddt = []
    for m in models:
        if m.plddt_per_residue:
            all_plddt.append(m.plddt_per_residue)

    if all_plddt:
        plddt_matrix = np.array(all_plddt)
        plddt_min = np.min(plddt_matrix, axis=0)
        plddt_max = np.max(plddt_matrix, axis=0)
        plddt_mean = np.mean(plddt_matrix, axis=0)

        x = np.arange(1, n_res + 1)
        ax2.fill_between(x, plddt_min, plddt_max, alpha=0.2,
                         color="steelblue", label="Range")
        ax2.plot(x, plddt_mean, linewidth=1.5, color="steelblue",
                 label="Mean across models")
        ax2.plot(x, plddt_min, linewidth=1.0, color="red",
                 linestyle="--", alpha=0.7, label="Min across models")
        ax2.axhline(y=70, color="gray", linestyle="--",
                    linewidth=0.5, alpha=0.5)
        ax2.set_xlabel("Residue Number")
        ax2.set_ylabel("pLDDT")
        ax2.set_title("Consensus Confidence Across Models")
        ax2.set_xlim(0, n_res + 1)
        ax2.set_ylim(0, 105)
        ax2.legend(loc="lower left", fontsize=8, framealpha=0.9)
        ax2.grid(axis="y", alpha=0.2)

    plt.tight_layout()

    out_path = output_dir / f"{results.target_name}_coverage.png"
    fig.savefig(out_path, dpi=PUBLICATION_DPI, bbox_inches="tight")
    plt.close(fig)

    pdf_path = output_dir / f"{results.target_name}_coverage.pdf"
    fig.savefig(pdf_path, bbox_inches="tight")

    logger.info(f"Saved coverage analysis: {out_path}")
    return out_path


# ---------------------------------------------------------------------------
# 3D Visualization helpers
# ---------------------------------------------------------------------------

def generate_pymol_script(
    metrics: ModelMetrics,
    output_dir: Path,
    target_name: str,
) -> Path:
    """
    Generate a PyMOL script to visualize the structure with pLDDT coloring.

    Returns:
        Path to the generated PyMOL script.
    """
    pdb_path = os.path.abspath(metrics.pdb_path)
    script_path = output_dir / f"{target_name}_rank_{metrics.rank:03d}_pymol.pml"

    pymol_script = f"""# PyMOL visualization script for {target_name}
# Model: {metrics.model_name}
# Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}

# Load structure
load {pdb_path}, model

# Remove waters
remove resn HOH

# Color by pLDDT (B-factor column in AlphaFold PDB files)
spectrum b, red_yellow_green_cyan_blue, model, minimum=0, maximum=100

# Set representation
show cartoon, model
set cartoon_transparency, 0.1

# Set background
bg_color white

# Set quality
set ray_trace_mode, 1
set antialias, 2

# Orient and zoom
orient
zoom

# Save session
save {output_dir / f"{target_name}_rank_{metrics.rank:03d}.pse"}

# Render publication-quality image
ray 1920, 1080
png {output_dir / f"{target_name}_rank_{metrics.rank:03d}_3d.png"}, dpi={PUBLICATION_DPI}

# Labels
set label_size, -12
set label_position, (0, 0, 0)

echo "pLDDT Statistics:"
echo "  Mean: {metrics.plddt_mean:.1f}"
echo "  Median: {metrics.plddt_median:.1f}"
echo "  Min: {metrics.plddt_min:.1f}"
echo "  Max: {metrics.plddt_max:.1f}"
echo "  Residues: {metrics.num_residues}"
"""
    with open(script_path, "w") as fh:
        fh.write(pymol_script)

    logger.info(f"Saved PyMOL script: {script_path}")
    return script_path


def generate_py3dmol_html(
    metrics: ModelMetrics,
    output_dir: Path,
    target_name: str,
) -> Path:
    """
    Generate an interactive HTML file with py3Dmol visualization.

    Returns:
        Path to the generated HTML file.
    """
    if not HAS_PY3DMOL:
        logger.warning("py3Dmol not installed; skipping interactive HTML")
        return None

    try:
        with open(metrics.pdb_path, "r") as fh:
            pdb_data = fh.read()
    except IOError as exc:
        logger.error(f"Cannot read PDB for py3Dmol: {exc}")
        return None

    view = py3Dmol.view(width=800, height=600)
    view.addModel(pdb_data, "pdb")
    view.setStyle({"cartoon": {"color": "spectrum"}})
    view.zoomTo()
    view.setBackgroundColor("0xffffff")

    # Color by B-factor (pLDDT)
    view.setStyle({"cartoon": {"colorscheme": "bfactor"}})

    html_content = f"""<!DOCTYPE html>
<html>
<head>
    <title>{target_name} — {metrics.model_name}</title>
    <meta charset="utf-8">
    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 20px; }}
        .viewer {{ width: 800px; height: 600px; position: relative; }}
        .info {{ margin-top: 10px; font-size: 14px; }}
        .metrics {{ background: #f5f5f5; padding: 15px; border-radius: 8px;
                    margin-top: 10px; max-width: 800px; }}
        .metric {{ display: inline-block; margin-right: 20px; }}
        .metric-label {{ font-weight: bold; color: #333; }}
        .metric-value {{ color: #1f77b4; }}
    </style>
</head>
<body>
    <h2>{target_name} — Interactive 3D Structure</h2>
    <p><strong>Model:</strong> {metrics.model_name}</p>
    <div class="viewer" id="viewer"></div>
    <div class="metrics">
        <h3>Model Quality Metrics</h3>
        <span class="metric">
            <span class="metric-label">Mean pLDDT:</span>
            <span class="metric-value">{metrics.plddt_mean:.1f}</span>
        </span>
        <span class="metric">
            <span class="metric-label">Median pLDDT:</span>
            <span class="metric-value">{metrics.plddt_median:.1f}</span>
        </span>
        <span class="metric">
            <span class="metric-label">pLDDT Std:</span>
            <span class="metric-value">{metrics.plddt_std:.1f}</span>
        </span>
        <span class="metric">
            <span class="metric-label">Residues (>=70):</span>
            <span class="metric-value">{metrics.plddt_confident_frac*100:.1f}%</span>
        </span>
        <span class="metric">
            <span class="metric-label">Residues (>=90):</span>
            <span class="metric-value">{metrics.plddt_very_high_frac*100:.1f}%</span>
        </span>
        <span class="metric">
            <span class="metric-label">Mean PAE:</span>
            <span class="metric-value">{metrics.pae_mean:.1f} Å</span>
        </span>
        <span class="metric">
            <span class="metric-label">Max PAE:</span>
            <span class="metric-value">{metrics.pae_max:.1f} Å</span>
        </span>
    </div>
    <script>
        let viewer = $3Dmol.createViewer("viewer", {{
            backgroundColor: "white"
        }});
        viewer.addModel(`{pdb_data}`, "pdb");
        viewer.setStyle({{}}, {{cartoon: {{colorscheme: 'bfactor'}}}});
        viewer.zoomTo();
        viewer.render();
        viewer.zoom(0.9, 2000);
    </script>
</body>
</html>"""

    html_path = output_dir / f"{target_name}_rank_{metrics.rank:03d}_3d.html"
    with open(html_path, "w") as fh:
        fh.write(html_content)

    logger.info(f"Saved interactive 3D HTML: {html_path}")
    return html_path


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------

def export_metrics_csv(
    results: AssessmentResults,
    output_dir: Path,
) -> Path:
    """Export all model metrics to a CSV file."""
    csv_path = output_dir / f"{results.target_name}_model_metrics.csv"

    if not results.models:
        logger.warning("No models to export")
        return csv_path

    fieldnames = list(results.models[0].to_dict().keys())
    with open(csv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for m in results.models:
            writer.writerow(m.to_dict())

    logger.info(f"Exported metrics CSV: {csv_path}")
    return csv_path


def generate_selected_model_report(
    metrics: ModelMetrics,
    results: AssessmentResults,
    output_dir: Path,
) -> Path:
    """Generate a detailed report for the selected model."""
    report_path = output_dir / f"{results.target_name}_selected_model_rank_{metrics.rank:03d}_report.txt"

    # Determine confidence level
    if metrics.plddt_mean >= 90:
        overall_confidence = "VERY HIGH"
    elif metrics.plddt_mean >= 70:
        overall_confidence = "HIGH"
    elif metrics.plddt_mean >= 50:
        overall_confidence = "LOW"
    else:
        overall_confidence = "VERY LOW"

    # Confidence category distribution
    plddt_arr = np.array(metrics.plddt_per_residue, dtype=float)
    n_very_high = int(np.sum(plddt_arr >= 90))
    n_confident = int(np.sum((plddt_arr >= 70) & (plddt_arr < 90)))
    n_low = int(np.sum((plddt_arr >= 50) & (plddt_arr < 70)))
    n_very_low = int(np.sum(plddt_arr < 50))
    n_total = len(plddt_arr)

    # Low-confidence regions (consecutive residues with pLDDT < 70)
    low_regions = []
    in_low = False
    start = 0
    for i, val in enumerate(plddt_arr):
        if val < 70 and not in_low:
            in_low = True
            start = i + 1
        elif val >= 70 and in_low:
            in_low = False
            low_regions.append((start, i, float(np.mean(plddt_arr[start-1:i]))))
    if in_low:
        low_regions.append((start, len(plddt_arr),
                            float(np.mean(plddt_arr[start:]))))

    report = f"""
{'='*70}
  ALPHAFOLD MODEL ASSESSMENT REPORT
{'='*70}

  Target:           {results.target_name}
  Model Rank:       {metrics.rank}
  Model Name:       {metrics.model_name}
  PDB File:         {metrics.pdb_path}
  Scores File:      {metrics.scores_path}
  Generated:        {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}

{'─'*70}
  OVERALL QUALITY ASSESSMENT
{'─'*70}

  Overall Confidence Level:  {overall_confidence}

  pLDDT Statistics:
    Mean:                     {metrics.plddt_mean:.2f}
    Median:                   {metrics.plddt_median:.2f}
    Std Dev:                  {metrics.plddt_std:.2f}
    Min:                      {metrics.plddt_min:.2f}
    Max:                      {metrics.plddt_max:.2f}

  PAE Statistics:
    Mean:                     {metrics.pae_mean:.2f} Å
    Median:                   {metrics.pae_median:.2f} Å
    Max:                      {metrics.pae_max:.2f} Å
    Max (from scores):        {metrics.max_pae:.2f} Å

{'─'*70}
  STRUCTURE DETAILS
{'─'*70}

  Number of Residues:         {metrics.num_residues}
  Sequence Length:            {len(results.sequence) if results.sequence else 'N/A'}
  Sequence:                   {results.sequence[:80]}{'...' if len(results.sequence) > 80 else ''}

{'─'*70}
  CONFIDENCE DISTRIBUTION
{'─'*70}

  pLDDT >= 90 (Very High):    {n_very_high:>5d} residues  ({n_very_high/n_total*100:>5.1f}%)
  pLDDT  70-90 (Confident):   {n_confident:>5d} residues  ({n_confident/n_total*100:>5.1f}%)
  pLDDT  50-70 (Low):         {n_low:>5d} residues  ({n_low/n_total*100:>5.1f}%)
  pLDDT  < 50 (Very Low):     {n_very_low:>5d} residues  ({n_very_low/n_total*100:>5.1f}%)

  High-Confidence Fraction    {metrics.plddt_confident_frac*100:.1f}%
  Very-High-Confidence Frac   {metrics.plddt_very_high_frac*100:.1f}%

{'─'*70}
  LOW-CONFIDENCE REGIONS (pLDDT < 70)
{'─'*70}

"""
    if low_regions:
        report += f"  Found {len(low_regions)} low-confidence region(s):\n\n"
        report += f"  {'Region':<10}{'Residues':<25}{'Mean pLDDT':<15}{'Length':<10}\n"
        report += f"  {'─'*10}{'─'*25}{'─'*15}{'─'*10}\n"
        for i, (start, end, mean_val) in enumerate(low_regions):
            report += f"  {i+1:<10}{start:>5} - {end:<15}  {mean_val:>10.1f}      {end - start + 1:>6d}\n"
    else:
        report += "  No low-confidence regions found. All residues have pLDDT >= 70.\n"

    report += f"""
{'─'*70}
  RANKING SCORES
{'─'*70}

"""
    if metrics.ptm is not None:
        report += f"  pTM score:                  {metrics.ptm:.4f}\n"
    if metrics.iptm is not None:
        report += f"  ipTM score:                 {metrics.iptm:.4f}\n"
    if metrics.ranking_confidence is not None:
        report += f"  Ranking confidence:         {metrics.ranking_confidence:.4f}\n"
    if metrics.extra_scores:
        for k, v in metrics.extra_scores.items():
            report += f"  {k}:                       {v}\n"

    report += f"""
{'─'*70}
  MODEL RANKING CONTEXT
{'─'*70}

  This model is ranked #{metrics.rank} out of {len(results.models)} models.

  Top 5 models by rank:

  {'Rank':<8}{'Mean pLDDT':<15}{'Mean PAE':<15}{'pTM':<10}{'Model':<45}
  {'─'*8}{'─'*15}{'─'*15}{'─'*10}{'─'*45}
"""
    for m in results.models[:5]:
        ptm_str = f"{m.ptm:.3f}" if m.ptm is not None else "N/A"
        marker = " <<< SELECTED" if m.rank == metrics.rank else ""
        report += (f"  {m.rank:<8}{m.plddt_mean:<15.1f}{m.pae_mean:<15.1f}"
                    f"{ptm_str:<10}{m.model_name}{marker}\n")

    report += f"""
{'─'*70}
  RECOMMENDATIONS
{'─'*70}

"""
    recommendations = []
    if metrics.plddt_mean >= 90:
        recommendations.append(
            "- Structure is of very high quality. Suitable for downstream "
            "applications including docking and mechanistic studies."
        )
    elif metrics.plddt_mean >= 70:
        recommendations.append(
            "- Structure is of good quality. Suitable for most applications. "
            "Exercise caution with low-confidence regions."
        )
    else:
        recommendations.append(
            "- Structure has moderate/low confidence. Consider running "
            "additional models or using experimental validation."
        )

    if low_regions:
        longest = max(low_regions, key=lambda r: r[1] - r[0])
        recommendations.append(
            f"- Low-confidence region detected (residues {longest[0]}-{longest[1]}, "
            f"length {longest[1] - longest[0] + 1}). "
            f"These regions may be disordered or flexible."
        )

    if metrics.pae_mean > 15:
        recommendations.append(
            "- Mean PAE is elevated (>15 Å). Domain orientations may be "
            "uncertain. Consider domain-level analysis."
        )
    else:
        recommendations.append(
            "- Mean PAE is low, indicating good inter-residue distance "
            "predictions and reliable domain packing."
        )

    if metrics.plddt_very_high_frac < 0.5:
        recommendations.append(
            "- Less than 50% of residues have very high confidence (pLDDT > 90). "
            "Consider this when interpreting structural features."
        )

    for rec in recommendations:
        report += f"  {rec}\n"

    report += f"""
{'─'*70}
  CONFIGURATION
{'─'*70}

"""
    if results.config:
        for k, v in results.config.items():
            report += f"  {k}: {v}\n"
    else:
        report += "  No configuration data available.\n"

    report += f"""
{'='*70}
  END OF REPORT
{'='*70}
"""

    with open(report_path, "w") as fh:
        fh.write(report)

    logger.info(f"Saved selected model report: {report_path}")
    return report_path


# ---------------------------------------------------------------------------
# Interactive model selection
# ---------------------------------------------------------------------------

def display_model_table(results: AssessmentResults) -> None:
    """Print a formatted table of all models to the console."""
    models = results.models
    if not models:
        print("No models found.")
        return

    width = max(80, 40 + len(models[0].model_name))
    print("\n" + "=" * width)
    print(f"  AlphaFold Model Assessment — {results.target_name}")
    print("=" * width)
    print(f"  Total models: {len(models)}")
    print(f"  Sequence length: {models[0].num_residues if models else 'N/A'} residues")
    print("=" * width)

    header = (f"  {'Rank':<6} {'Model':<45} {'pLDDT':<8} "
              f"{'PAE':<8} {'Conf%':<8} {'pTM':<8}")
    print(header)
    print("  " + "-" * (len(header) - 2))

    for m in models:
        ptm_str = f"{m.ptm:.3f}" if m.ptm is not None else "N/A"
        print(f"  {m.rank:<6} {m.model_name:<45} {m.plddt_mean:<8.1f} "
              f"{m.pae_mean:<8.1f} {m.plddt_confident_frac*100:<8.1f} {ptm_str:<8}")

    print("=" * width)
    print()


def select_model_interactive(results: AssessmentResults) -> Optional[ModelMetrics]:
    """
    Interactive model selection via console input.

    Returns:
        Selected ModelMetrics or None.
    """
    display_model_table(results)

    models = results.models
    if not models:
        return None

    # Auto-select best (rank 1) as default
    best = models[0]
    print(f"  Best model: Rank {best.rank} "
          f"(mean pLDDT={best.plddt_mean:.1f}, PAE={best.pae_mean:.1f})\n")

    try:
        choice = input(
            f"  Select model rank (1-{len(models)}, Enter={best.rank}): "
        ).strip()
        if not choice:
            return best
        rank = int(choice)
        for m in models:
            if m.rank == rank:
                return m
        print(f"  Rank {rank} not found. Selecting best model.")
        return best
    except (ValueError, EOFError, KeyboardInterrupt):
        print("\n  Invalid input. Selecting best model.")
        return best


def select_model_auto(results: AssessmentResults) -> Optional[ModelMetrics]:
    """Automatically select the best model (rank 1)."""
    if not results.models:
        return None
    best = results.models[0]
    logger.info(f"Auto-selected best model: Rank {best.rank} "
                f"(mean pLDDT={best.plddt_mean:.1f}, PAE={best.pae_mean:.1f})")
    return best


# ---------------------------------------------------------------------------
# Main CLI
# ---------------------------------------------------------------------------

def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="AlphaFold Model Assessment & Visualization Suite",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent("""\
            Examples:
              # Interactive mode with auto-detection of target directory
              python alphafold_assess.py --target_dir ./2-MURA__3b4d1

              # Auto-select best model, generate 3D visualizations
              python alphafold_assess.py --target_dir ./2-MURA__3b4d1 \\
                  --select_model best --generate_3d

              # Custom output directory, select rank 3
              python alphafold_assess.py --target_dir ./2-MURA__3b4d1 \\
                  --output_dir ./results --select_model 3

              # Process all subdirectories automatically
              python alphafold_assess.py --target_dir . --process_all
        """),
    )

    parser.add_argument(
        "--target_dir",
        type=str,
        default=".",
        help="Path to the AlphaFold target directory (default: current dir)",
    )
    parser.add_argument(
        "--output_dir",
        type=str,
        default=None,
        help="Output directory for results (default: <target_dir>/assessment_output)",
    )
    parser.add_argument(
        "--select_model",
        type=str,
        default="best",
        choices=["best", "interactive"],
        help="Model selection mode: 'best' for auto-select rank 1, "
             "'interactive' for console prompt (default: best)",
    )
    parser.add_argument(
        "--selected_rank",
        type=int,
        default=None,
        help="Directly select a specific rank number (overrides --select_model)",
    )
    parser.add_argument(
        "--generate_3d",
        action="store_true",
        default=False,
        help="Generate 3D visualization files (PyMOL scripts + interactive HTML)",
    )
    parser.add_argument(
        "--process_all",
        action="store_true",
        default=False,
        help="Automatically discover and process all subdirectories with AF data",
    )
    parser.add_argument(
        "--top_n",
        type=int,
        default=10,
        help="Number of top models to include in comparison plots (default: 10)",
    )
    parser.add_argument(
        "--verbose", "-v",
        action="store_true",
        default=False,
        help="Enable verbose/debug logging",
    )

    return parser.parse_args(argv)


def find_alphafold_directories(base_dir: Path) -> List[Path]:
    """
    Recursively find directories that contain AlphaFold output files.

    A directory is considered an AF output dir if it contains
    *_scores_rank_*.json files.
    """
    af_dirs = []
    for json_file in base_dir.rglob("*_scores_rank_*.json"):
        af_dirs.append(json_file.parent)
    return sorted(set(af_dirs))


def run_assessment(
    target_dir: Path,
    output_dir: Path,
    select_model: str = "best",
    selected_rank: Optional[int] = None,
    generate_3d: bool = False,
    top_n: int = 10,
) -> Optional[AssessmentResults]:
    """
    Run the full assessment pipeline.

    Args:
        target_dir: path to target directory
        output_dir: path to output directory
        select_model: 'best' or 'interactive'
        selected_rank: if set, directly select this rank
        generate_3d: whether to generate 3D viz files
        top_n: number of models for comparison plots

    Returns:
        AssessmentResults instance or None on failure.
    """
    logger.info(f"Processing target: {target_dir}")

    # Discover models
    try:
        target_dir, prefix, ranks = discover_models(target_dir)
    except (FileNotFoundError, ValueError) as exc:
        logger.error(str(exc))
        return None

    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Output directory: {output_dir}")

    # Run assessment
    results = assess_all_models(target_dir, str(prefix), ranks)
    if not results.models:
        logger.error("No models were successfully assessed")
        return None

    # Export metrics CSV
    export_metrics_csv(results, output_dir)

    # ---- Generate visualizations for ALL models ----
    logger.info("Generating per-model visualizations...")
    for m in _progress_iter(results.models, desc="Plotting models"):
        if m.plddt_per_residue:
            plot_plddt_per_residue(m, output_dir, results.target_name)
        if m.pae_matrix is not None:
            plot_pae_heatmap(m, output_dir, results.target_name)

    # ---- Multi-model comparison ----
    logger.info("Generating multi-model comparison...")
    plot_multi_model_comparison(results, output_dir, top_n=top_n)

    # ---- Summary dashboard ----
    logger.info("Generating summary dashboard...")
    plot_summary_dashboard(results, output_dir)

    # ---- Coverage analysis ----
    logger.info("Generating coverage analysis...")
    plot_coverage_analysis(results, output_dir)

    # ---- 3D visualization files ----
    if generate_3d:
        logger.info("Generating 3D visualization files...")
        for m in _progress_iter(results.models, desc="3D viz"):
            generate_pymol_script(m, output_dir, results.target_name)
            generate_py3dmol_html(m, output_dir, results.target_name)

    # ---- Model selection ----
    if selected_rank is not None:
        # Direct rank selection
        selected = None
        for m in results.models:
            if m.rank == selected_rank:
                selected = m
                break
        if selected is None:
            logger.warning(f"Rank {selected_rank} not found. Using best model.")
            selected = results.models[0]
    elif select_model == "interactive":
        selected = select_model_interactive(results)
    else:
        selected = select_model_auto(results)

    # ---- Generate selected model report ----
    if selected:
        logger.info(f"Generating report for selected model (Rank {selected.rank})...")
        generate_selected_model_report(selected, results, output_dir)

        # Also generate 3D viz for selected model even if generate_3d is False
        if not generate_3d:
            generate_pymol_script(selected, output_dir, results.target_name)
            generate_py3dmol_html(selected, output_dir, results.target_name)

        display_model_table(results)
        print(f"\n  Selected Model: Rank {selected.rank}")
        print(f"    Mean pLDDT:  {selected.plddt_mean:.1f}")
        print(f"    Mean PAE:    {selected.pae_mean:.1f} Å")
        print(f"    Confident:   {selected.plddt_confident_frac*100:.1f}%")
        if selected.ptm is not None:
            print(f"    pTM:         {selected.ptm:.3f}")
        print(f"\n  Report saved to: {output_dir}")
        print()

    logger.info(f"Assessment complete. Results in: {output_dir}")
    return results


def main(argv: Optional[List[str]] = None) -> int:
    """Main entry point."""
    args = parse_args(argv)

    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    base_dir = Path(args.target_dir).resolve()

    if args.process_all:
        # Find all AF directories
        af_dirs = find_alphafold_directories(base_dir)
        if not af_dirs:
            logger.error(f"No AlphaFold directories found under {base_dir}")
            return 1

        logger.info(f"Found {len(af_dirs)} AlphaFold directories")
        success_count = 0
        for af_dir in af_dirs:
            out_dir = af_dir / "assessment_output"
            result = run_assessment(
                target_dir=af_dir,
                output_dir=out_dir,
                select_model=args.select_model,
                selected_rank=args.selected_rank,
                generate_3d=args.generate_3d,
                top_n=args.top_n,
            )
            if result is not None:
                success_count += 1
        logger.info(f"Processed {success_count}/{len(af_dirs)} directories successfully")
        return 0 if success_count == len(af_dirs) else 1
    else:
        # Process single directory
        out_dir = (
            Path(args.output_dir).resolve()
            if args.output_dir
            else base_dir / "assessment_output"
        )

        result = run_assessment(
            target_dir=base_dir,
            output_dir=out_dir,
            select_model=args.select_model,
            selected_rank=args.selected_rank,
            generate_3d=args.generate_3d,
            top_n=args.top_n,
        )
        return 0 if result is not None else 1


if __name__ == "__main__":
    sys.exit(main())
