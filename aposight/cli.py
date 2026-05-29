import argparse
import csv
import json
import statistics
import shutil
import sys
from importlib import metadata
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from aposight.align.transform import apply_transform
from aposight.align.two_pass import align_two_pass
from aposight.align.tmalign import get_ca_atoms
from aposight.box import compute_from_coords
from aposight.clash import ligand_backbone_clash_report
from aposight.confidence import (
    assign_confidence,
    mean_pae_over_residues,
    mean_plddt_over_residues,
    passes_pae_filter,
)
from aposight.consensus import reconcile
from aposight.errors import RefusalError
from aposight.p2rank.runner import P2RankRunner
from aposight.report import write_sidecar
from aposight.schema import SiteRow, write_csv, write_excel
from aposight.template.fetch import fetch_pdb
from aposight.template.holo_pocket import get_holo_pocket
from aposight.template.search import TemplateCandidate, search_templates
from aposight.template.selector import SelectionResult, decide


def parse_args():
    parser = argparse.ArgumentParser(description="ApoSight: AlphaFold Pocket Transfer & Prediction Tool")
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--af", required=True, type=Path)
    run_parser.add_argument("--template", type=str)
    run_parser.add_argument("--ligand", type=str, default=None, help="Optional ligand CCD code for template mode")
    run_parser.add_argument("--mode", choices=["auto", "template", "p2rank", "consensus"], default="consensus")
    run_parser.add_argument("--strict", action="store_true")
    run_parser.add_argument("--out", type=Path, default=Path("."))

    run_parser.add_argument("--min-tm-score", type=float, default=0.7)
    run_parser.add_argument("--min-aligned-residues", type=int, default=20)
    run_parser.add_argument("--box-buffer", type=float, default=8.0)
    run_parser.add_argument("--box-min-size", type=float, default=16.0)
    run_parser.add_argument("--pocket-contact-radius", type=float, default=5.0)
    run_parser.add_argument("--pae-threshold", type=float, default=10.0)
    run_parser.add_argument("--clash-distance", type=float, default=1.5)
    run_parser.add_argument("--clash-max-pairs", type=int, default=5)
    run_parser.add_argument("--allow-clashes", action="store_true")
    run_parser.add_argument("--consensus-distance-threshold", type=float, default=5.0)
    run_parser.add_argument("--consensus-jaccard-threshold", type=float, default=0.5)
    run_parser.add_argument("--consensus-require-and", action="store_true")
    run_parser.add_argument("--min-p2rank-probability", type=float, default=0.30)
    run_parser.add_argument("--p2rank-binary", type=str, default="prank")
    run_parser.add_argument("--p2rank-profile", type=str, default="alphafold")
    run_parser.add_argument(
        "--pae-index-map",
        type=Path,
        default=None,
        help="Optional JSON/CSV/TSV mapping of residue IDs to PAE matrix indices.",
    )
    run_parser.add_argument(
        "--write-transferred-ligand",
        dest="write_transferred_ligand",
        action="store_true",
        default=True,
        help="Write transferred ligand coordinates (template mode) as <target>_transferred_ligand.pdb.",
    )
    run_parser.add_argument(
        "--no-write-transferred-ligand",
        dest="write_transferred_ligand",
        action="store_false",
        help="Disable transferred ligand PDB artifact output.",
    )
    run_parser.add_argument("--identity-floor", type=float, default=0.50)
    run_parser.add_argument("--separation-gap", type=float, default=0.05)
    run_parser.add_argument("--search-top-k", type=int, default=5)

    batch_parser = subparsers.add_parser("batch")
    batch_parser.add_argument("--manifest", required=True, type=Path)
    batch_parser.add_argument("--strict", action="store_true")
    batch_parser.add_argument("--out", type=Path, default=Path("."))
    batch_parser.add_argument("--mode", choices=["auto", "template", "p2rank", "consensus"], default="consensus")
    batch_parser.add_argument("--p2rank-binary", type=str, default="prank")
    batch_parser.add_argument("--p2rank-profile", type=str, default="alphafold")
    batch_parser.add_argument(
        "--pae-index-map",
        type=Path,
        default=None,
        help="Optional JSON/CSV/TSV mapping of residue IDs to PAE matrix indices.",
    )
    batch_parser.add_argument("--min-tm-score", type=float, default=0.7)
    batch_parser.add_argument("--min-aligned-residues", type=int, default=20)
    batch_parser.add_argument("--identity-floor", type=float, default=0.50)
    batch_parser.add_argument("--separation-gap", type=float, default=0.05)
    batch_parser.add_argument("--search-top-k", type=int, default=5)
    batch_parser.add_argument("--box-buffer", type=float, default=8.0)
    batch_parser.add_argument("--box-min-size", type=float, default=16.0)
    batch_parser.add_argument("--pocket-contact-radius", type=float, default=5.0)
    batch_parser.add_argument("--pae-threshold", type=float, default=10.0)
    batch_parser.add_argument("--clash-distance", type=float, default=1.5)
    batch_parser.add_argument("--clash-max-pairs", type=int, default=5)
    batch_parser.add_argument("--allow-clashes", action="store_true")
    batch_parser.add_argument("--consensus-distance-threshold", type=float, default=5.0)
    batch_parser.add_argument("--consensus-jaccard-threshold", type=float, default=0.5)
    batch_parser.add_argument("--consensus-require-and", action="store_true")
    batch_parser.add_argument("--min-p2rank-probability", type=float, default=0.30)
    batch_parser.add_argument(
        "--write-transferred-ligand",
        dest="write_transferred_ligand",
        action="store_true",
        default=True,
        help="Write transferred ligand coordinates (template mode) as <target>_transferred_ligand.pdb.",
    )
    batch_parser.add_argument(
        "--no-write-transferred-ligand",
        dest="write_transferred_ligand",
        action="store_false",
        help="Disable transferred ligand PDB artifact output.",
    )

    search_parser = subparsers.add_parser("search-template")
    search_parser.add_argument("--af", required=True, type=Path)
    search_parser.add_argument("--top", type=int, default=5)
    search_parser.add_argument("--identity-floor", type=float, default=0.50)
    search_parser.add_argument("--separation-gap", type=float, default=0.05)
    search_parser.add_argument("--strict", action="store_true")

    assess_parser = subparsers.add_parser("assess", help="Assess AlphaFold results")
    assess_parser.add_argument("--target_dir", type=str, default=".", help="Path to the AlphaFold target directory")
    assess_parser.add_argument("--output_dir", type=str, default=None, help="Output directory for results")
    assess_parser.add_argument("--select_model", type=str, default="best", choices=["best", "interactive"], help="Model selection mode")
    assess_parser.add_argument("--selected_rank", type=int, default=None, help="Explicitly select model by rank")
    assess_parser.add_argument("--generate_3d", action="store_true", help="Generate interactive 3D HTML visualizations")
    assess_parser.add_argument("--top_n", type=int, default=5, help="Number of top models to plot")
    assess_parser.add_argument("--process_all", action="store_true", help="Process all AlphaFold subdirectories recursively")
    assess_parser.add_argument("--verbose", action="store_true", help="Enable verbose logging")

    benchmark_parser = subparsers.add_parser("benchmark", help="Run benchmark metrics on prepared CSV table")
    benchmark_parser.add_argument("--input", required=True, type=Path, help="CSV with target_id,pred_x,pred_y,pred_z,true_x,true_y,true_z")
    benchmark_parser.add_argument("--name", type=str, default="benchmark")
    benchmark_parser.add_argument("--out", type=Path, default=None, help="Optional JSON report output path")

    return parser.parse_args()


def _warning(reason: str, message: str) -> Dict[str, str]:
    return {"reason": reason, "message": message}


def _safe_version(pkg: str) -> str:
    try:
        return metadata.version(pkg)
    except metadata.PackageNotFoundError:
        return "unknown"


def _af_target_id(af_path: Path) -> str:
    stem = af_path.stem
    for marker in ("_relaxed_rank_", "_unrelaxed_rank_", "_rank_"):
        idx = stem.find(marker)
        if idx > 0:
            return stem[:idx]
    return stem


def _row_from_rotation_translation(rotation: np.ndarray, translation: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Convert y = x @ R + t transform into inverse transform x = y @ R_inv + t_inv.
    """
    r_inv = rotation.T
    t_inv = -translation @ r_inv
    return r_inv, t_inv


def _write_transferred_ligand_pdb(ligand_atoms, transferred_coords: np.ndarray, out_path: Path) -> None:
    """
    Persist transferred ligand coordinates as a PDB file for downstream
    relaxation workflows.
    """
    import biotite.structure.io.pdb as pdb

    ligand_out = ligand_atoms.copy()
    ligand_out.coord = np.asarray(transferred_coords, dtype=float)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pdb_file = pdb.PDBFile()
    pdb.set_structure(pdb_file, ligand_out)
    pdb_file.write(str(out_path))


def _load_af_structure(af_path: Path):
    import biotite.structure.io.pdb as pdb

    af_file = pdb.PDBFile.read(str(af_path))
    return pdb.get_structure(af_file, model=1, extra_fields=["b_factor"])


def _extract_af_sequence(af_structure) -> str:
    from biotite.sequence import ProteinSequence

    ca = get_ca_atoms(af_structure)
    seq = []
    for res_name in ca.res_name:
        try:
            seq.append(ProteinSequence.convert_letter_3to1(res_name))
        except KeyError:
            seq.append("X")
    return "".join(seq)


def _load_pae_matrix(af_path: Path) -> Optional[np.ndarray]:
    folder = af_path.parent
    prefix = _af_target_id(af_path)
    candidates = sorted(folder.glob(f"{prefix}*predicted_aligned_error*.json"))
    if not candidates:
        candidates = sorted(folder.glob("*predicted_aligned_error*.json"))
    if not candidates:
        return None

    for candidate in candidates:
        try:
            with open(candidate, "r", encoding="utf-8") as fh:
                data = json.load(fh)
        except Exception:
            continue

        matrix = None
        if isinstance(data, dict):
            if "predicted_aligned_error" in data:
                matrix = data["predicted_aligned_error"]
            elif "pae" in data:
                matrix = data["pae"]
        elif isinstance(data, list) and data:
            if isinstance(data[0], dict) and "predicted_aligned_error" in data[0]:
                matrix = data[0]["predicted_aligned_error"]
            elif isinstance(data[0], list):
                matrix = data

        if matrix is None:
            continue
        try:
            arr = np.array(matrix, dtype=float)
        except Exception:
            continue
        if arr.ndim == 2 and arr.size > 0:
            return arr
    return None


def _load_pae_index_map(path: Optional[Path]) -> Dict[int, int]:
    """
    Load residue_id -> pae_index mapping from JSON/CSV/TSV.
    """
    if path is None:
        return {}
    if not path.exists():
        raise FileNotFoundError(f"PAE index map file not found: {path}")

    suffix = path.suffix.lower()
    mapping: Dict[int, int] = {}
    if suffix == ".json":
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        if not isinstance(data, dict):
            raise ValueError("PAE index JSON map must be an object of residue_id -> index")
        for key, value in data.items():
            mapping[int(key)] = int(value)
        return mapping

    delimiter = "\t" if suffix == ".tsv" else ","
    with open(path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("PAE index map table is missing headers")
        required = {"residue_id", "pae_index"}
        if not required.issubset(set(reader.fieldnames)):
            raise ValueError("PAE index map table must include columns residue_id,pae_index")
        for row in reader:
            mapping[int(row["residue_id"])] = int(row["pae_index"])
    return mapping


def _default_pae_index_map(af_structure, pae_matrix: Optional[np.ndarray]) -> Dict[int, int]:
    """
    Build a default residue_id -> index map from AF CA ordering.
    """
    if pae_matrix is None or pae_matrix.size == 0:
        return {}
    ca = get_ca_atoms(af_structure)
    mapping: Dict[int, int] = {}
    for idx, res_id in enumerate(ca.res_id.tolist()):
        rid = int(res_id)
        if rid not in mapping and idx < pae_matrix.shape[0]:
            mapping[rid] = idx
    return mapping


def _prompt_template_selection(shortlist: List[TemplateCandidate]) -> Optional[TemplateCandidate]:
    """
    Ask the user to pick one template candidate interactively.
    Returns selected candidate or None if user aborted.
    """
    if not shortlist:
        return None
    if not sys.stdin.isatty():
        return None

    print("Strict mode: pick one template candidate (or 'q' to abort):")
    for idx, hit in enumerate(shortlist, start=1):
        print(
            f"{idx:>2}. {hit.pdb_id}  seq_identity={hit.seq_identity:.3f}  "
            f"resolution={hit.resolution:.2f}  ligand={hit.ligand_id}  drug_like={hit.ligand_is_drug_like}"
        )

    while True:
        choice = input(f"Select template [1-{len(shortlist)}] or q: ").strip().lower()
        if choice in {"q", "quit", "abort"}:
            return None
        if not choice.isdigit():
            print("Invalid selection. Enter a rank number or 'q'.")
            continue
        idx = int(choice)
        if 1 <= idx <= len(shortlist):
            return shortlist[idx - 1]
        print("Selection out of range.")


def _compute_pae_stats(
    pae_matrix: Optional[np.ndarray],
    residue_ids: List[int],
    threshold: float,
    residue_index_map: Optional[Dict[int, int]] = None,
) -> Tuple[Optional[float], Optional[float], Optional[bool]]:
    if pae_matrix is None or len(residue_ids) == 0:
        return None, None, None
    mean_pae, max_pae = mean_pae_over_residues(
        pae_matrix,
        residue_ids,
        residue_index_map=residue_index_map,
    )
    return mean_pae, max_pae, passes_pae_filter(mean_pae, threshold=threshold)


def _euclidean3(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return float(np.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2))


def _run_benchmark_table(input_path: Path, name: str) -> Dict[str, Any]:
    rows = []
    with open(input_path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            pred = (float(row["pred_x"]), float(row["pred_y"]), float(row["pred_z"]))
            true = (float(row["true_x"]), float(row["true_y"]), float(row["true_z"]))
            rows.append((str(row["target_id"]), _euclidean3(pred, true)))

    if not rows:
        raise ValueError("Benchmark table is empty.")

    dists = [d for _, d in rows]
    n = len(dists)
    report = {
        "name": name,
        "n_targets": n,
        "mean_center_distance": float(sum(dists) / n),
        "median_center_distance": float(statistics.median(dists)),
        "recovery_le_2A": float(sum(d <= 2.0 for d in dists) / n),
        "recovery_le_3A": float(sum(d <= 3.0 for d in dists) / n),
        "recovery_le_5A": float(sum(d <= 5.0 for d in dists) / n),
    }
    return report


def _to_residue_string(residue_ids: List[int]) -> str:
    uniq = sorted(set(int(x) for x in residue_ids))
    return ",".join(str(x) for x in uniq)


def _selection_to_dict(selection: SelectionResult, thresholds: Dict[str, float]) -> Dict[str, Any]:
    shortlist = []
    for idx, hit in enumerate(selection.shortlist, start=1):
        shortlist.append(
            {
                "rank": idx,
                "pdb_id": hit.pdb_id,
                "seq_identity": hit.seq_identity,
                "e_value": hit.e_value,
                "resolution": hit.resolution,
                "ligand_id": hit.ligand_id,
                "ligand_is_drug_like": hit.ligand_is_drug_like,
            }
        )
    return {
        "decision": selection.decision,
        "selected_pdb_id": selection.selected_pdb_id,
        "shortlist": shortlist,
        "thresholds": thresholds,
    }


def _downgrade_confidence_for_clash(confidence: str) -> str:
    if confidence == "high":
        return "medium"
    if confidence == "medium":
        return "low"
    return confidence


def _resolve_template_path(
    template_spec: Optional[str], af_structure, args, is_batch: bool = False
) -> Tuple[Optional[Path], Optional[Dict[str, Any]], List[Dict[str, str]]]:
    warnings: List[Dict[str, str]] = []
    thresholds = {"identity_floor": args.identity_floor, "separation_gap": args.separation_gap}
    if not template_spec:
        return None, None, warnings

    raw = template_spec.strip()
    if raw.lower() == "auto":
        seq = _extract_af_sequence(af_structure)
        shortlist = search_templates(seq, top_k=args.search_top_k, identity_cutoff=0.3)
        if args.strict and not is_batch:
            selected = _prompt_template_selection(shortlist)
            if selected is None:
                decision = "strict_requires_tty" if not sys.stdin.isatty() else "user_aborted"
                selection = SelectionResult(
                    decision=decision,
                    selected_pdb_id=None,
                    shortlist=shortlist,
                )
                selection_dict = _selection_to_dict(selection, thresholds=thresholds)
                warnings.append(
                    _warning(
                        "template_selection_refused",
                        (
                            "Strict template selection requires an interactive choice."
                            if decision == "strict_requires_tty"
                            else "Template selection aborted by user."
                        ),
                    )
                )
                return None, selection_dict, warnings
            selection = SelectionResult(
                decision="user_selected",
                selected_pdb_id=selected.pdb_id,
                shortlist=shortlist,
            )
        else:
            selection = decide(
                shortlist,
                identity_floor=args.identity_floor,
                separation_gap=args.separation_gap,
                strict=args.strict,
                is_batch=is_batch,
            )
        selection_dict = _selection_to_dict(selection, thresholds=thresholds)
        if not selection.selected_pdb_id:
            warnings.append(
                _warning(
                    "template_selection_refused",
                    f"Template auto-selection decision={selection.decision}; no template picked.",
                )
            )
            return None, selection_dict, warnings
        try:
            template_path = fetch_pdb(selection.selected_pdb_id)
        except Exception as exc:
            warnings.append(_warning("template_fetch_failed", f"Failed to fetch template {selection.selected_pdb_id}: {exc}"))
            return None, selection_dict, warnings
        return template_path, selection_dict, warnings

    path_candidate = Path(raw)
    if path_candidate.exists():
        explicit = SelectionResult(
            decision="explicit_user_input",
            selected_pdb_id=path_candidate.stem,
            shortlist=[
                TemplateCandidate(
                    pdb_id=path_candidate.stem,
                    seq_identity=1.0,
                    e_value=0.0,
                    resolution=0.0,
                    ligand_id="",
                    ligand_is_drug_like=True,
                )
            ],
        )
        return path_candidate, _selection_to_dict(explicit, thresholds=thresholds), warnings

    if len(raw) == 4 and raw.isalnum():
        explicit = SelectionResult(
            decision="explicit_user_input",
            selected_pdb_id=raw.upper(),
            shortlist=[
                TemplateCandidate(
                    pdb_id=raw.upper(),
                    seq_identity=1.0,
                    e_value=0.0,
                    resolution=0.0,
                    ligand_id="",
                    ligand_is_drug_like=True,
                )
            ],
        )
        try:
            template_path = fetch_pdb(raw)
        except Exception as exc:
            warnings.append(_warning("template_fetch_failed", f"Failed to fetch template {raw}: {exc}"))
            return None, _selection_to_dict(explicit, thresholds=thresholds), warnings
        return template_path, _selection_to_dict(explicit, thresholds=thresholds), warnings

    warnings.append(_warning("invalid_template_spec", f"Template spec is not a path, 'auto', or PDB ID: {raw}"))
    return None, None, warnings


def _template_mode_row(
    af_structure,
    af_path: Path,
    template_path: Path,
    pae_matrix: Optional[np.ndarray],
    pae_index_map: Optional[Dict[int, int]],
    args,
    run_out_dir: Optional[Path] = None,
) -> Tuple[SiteRow, Dict[str, Any]]:
    target_id = _af_target_id(af_path)
    holo_structure, ligand_atoms, pocket_residue_ids, _ = get_holo_pocket(
        template_path,
        ligand_id=args.ligand,
        contact_radius=args.pocket_contact_radius,
    )

    pass2_sup, pass1_rmsd, pass2_rmsd = align_two_pass(
        mobile=af_structure,
        target=holo_structure,
        pocket_residue_ids=pocket_residue_ids,
        min_aligned_residues=args.min_aligned_residues,
        min_tm_score=args.min_tm_score,
    )

    r_inv, t_inv = _row_from_rotation_translation(pass2_sup.rotation, pass2_sup.translation)
    transferred_ligand = apply_transform(ligand_atoms.coord, r_inv, t_inv)
    center, size = compute_from_coords(transferred_ligand, buffer=args.box_buffer, min_size=args.box_min_size)

    af_ca = get_ca_atoms(af_structure)
    mapped_af_residue_ids = sorted({int(af_ca.res_id[m_idx]) for m_idx, _ in pass2_sup.aligned_residue_pairs})
    mean_plddt, min_plddt = mean_plddt_over_residues(af_structure, mapped_af_residue_ids)
    mean_pae, max_pae, pae_pass = _compute_pae_stats(
        pae_matrix,
        mapped_af_residue_ids,
        threshold=args.pae_threshold,
        residue_index_map=pae_index_map,
    )
    clash = ligand_backbone_clash_report(
        protein_atoms=af_structure,
        ligand_coords=transferred_ligand,
        clash_distance=args.clash_distance,
    )
    confidence = assign_confidence(mean_plddt, mean_pae=mean_pae)
    if clash.has_clash:
        confidence = _downgrade_confidence_for_clash(confidence)

    if clash.clash_count > args.clash_max_pairs and not args.allow_clashes:
        raise RefusalError(
            (
                f"Excessive clashes in transferred ligand: "
                f"{clash.clash_count} atoms within {args.clash_distance:.2f} A "
                f"(max allowed {args.clash_max_pairs})"
            ),
            reason="excessive_clashes",
        )

    min_clash_distance = clash.min_distance if np.isfinite(clash.min_distance) else None
    selected_ligand = args.ligand or (str(ligand_atoms.res_name[0]) if len(ligand_atoms) else "")
    transferred_ligand_pdb = None
    if args.write_transferred_ligand and run_out_dir is not None:
        transferred_ligand_pdb = run_out_dir / f"{af_path.stem}_transferred_ligand.pdb"
        _write_transferred_ligand_pdb(ligand_atoms, transferred_ligand, transferred_ligand_pdb)

    row = SiteRow(
        pdb_id=target_id,
        center_x=float(center[0]),
        center_y=float(center[1]),
        center_z=float(center[2]),
        size_x=float(size[0]),
        size_y=float(size[1]),
        size_z=float(size[2]),
        site_id="template_1",
        confidence=confidence,
        source_mode="template",
        pocket_residues=_to_residue_string(mapped_af_residue_ids),
        mean_plddt=mean_plddt,
        min_plddt=min_plddt,
        mean_pae=mean_pae,
        max_pae=max_pae,
        pae_pass=pae_pass,
        clash_count=clash.clash_count,
        min_clash_distance=min_clash_distance,
        has_steric_clash=clash.has_clash,
        selected_ligand=selected_ligand,
        protein_display_name=target_id,
        template_pdb=template_path.stem[:4].upper(),
    )

    details = {
        "template_pdb_path": str(template_path),
        "template_pdb_id": template_path.stem[:4].upper(),
        "pocket_residue_count": len(pocket_residue_ids),
        "mapped_af_residue_count": len(mapped_af_residue_ids),
        "pass1_rmsd": pass1_rmsd,
        "pass2_rmsd": pass2_rmsd,
        "tm_score": pass2_sup.tm_score,
        "n_aligned": pass2_sup.n_aligned,
        "selected_ligand": selected_ligand,
        "transferred_ligand_atom_count": int(len(ligand_atoms)),
        "transferred_ligand_pdb": str(transferred_ligand_pdb) if transferred_ligand_pdb is not None else None,
    }
    return row, details


def _p2rank_mode_row(
    af_structure,
    af_path: Path,
    pae_matrix: Optional[np.ndarray],
    pae_index_map: Optional[Dict[int, int]],
    args,
    run_out_dir: Optional[Path] = None,
) -> Tuple[SiteRow, Dict[str, Any]]:
    target_id = _af_target_id(af_path)
    runner = P2RankRunner(binary_path=args.p2rank_binary, profile=args.p2rank_profile)
    work_dir = run_out_dir if run_out_dir is not None else args.out
    pockets = runner.predict(af_path, work_dir=work_dir, top_n=1)
    pocket = pockets[0]
    residue_ids = sorted(set(int(x) for x in pocket.residue_ids))

    # Keep P2Rank center as authority for center coordinates.
    center = pocket.center
    if residue_ids:
        ca_mask = np.isin(af_structure.res_id, residue_ids) & (af_structure.atom_name == "CA")
        residue_coords = af_structure.coord[ca_mask]
        if len(residue_coords) > 0:
            _, size = compute_from_coords(residue_coords, buffer=args.box_buffer, min_size=args.box_min_size)
        else:
            _, size = compute_from_coords(np.array([center]), buffer=args.box_buffer, min_size=args.box_min_size)
    else:
        _, size = compute_from_coords(np.array([center]), buffer=args.box_buffer, min_size=args.box_min_size)

    mean_plddt, min_plddt = mean_plddt_over_residues(af_structure, residue_ids)
    mean_pae, max_pae, pae_pass = _compute_pae_stats(
        pae_matrix,
        residue_ids,
        threshold=args.pae_threshold,
        residue_index_map=pae_index_map,
    )
    confidence = assign_confidence(mean_plddt, mean_pae=mean_pae)

    row = SiteRow(
        pdb_id=target_id,
        center_x=float(center[0]),
        center_y=float(center[1]),
        center_z=float(center[2]),
        size_x=float(size[0]),
        size_y=float(size[1]),
        size_z=float(size[2]),
        site_id="p2rank_1",
        confidence=confidence,
        source_mode="p2rank",
        pocket_residues=_to_residue_string(residue_ids),
        mean_plddt=mean_plddt,
        min_plddt=min_plddt,
        mean_pae=mean_pae,
        max_pae=max_pae,
        pae_pass=pae_pass,
        p2rank_score=pocket.score,
        p2rank_probability=pocket.probability,
        protein_display_name=target_id,
    )

    details = {
        "rank": pocket.rank,
        "score": pocket.score,
        "probability": pocket.probability,
        "center": [float(center[0]), float(center[1]), float(center[2])],
        "residue_count": len(residue_ids),
    }
    return row, details


def _single_run(
    af_path: Path,
    template_spec: Optional[str],
    mode: str,
    args,
    is_batch: bool = False,
    run_out_dir: Optional[Path] = None,
) -> Tuple[List[SiteRow], Dict[str, Any], int]:
    warnings: List[Dict[str, str]] = []
    template_selection = None
    alignment_details = None
    template_details = None
    p2rank_details = None

    target_id = _af_target_id(af_path)
    af_structure = _load_af_structure(af_path)
    pae_matrix = _load_pae_matrix(af_path)
    pae_index_map = _default_pae_index_map(af_structure, pae_matrix)
    if args.pae_index_map is not None:
        try:
            user_map = _load_pae_index_map(args.pae_index_map)
            pae_index_map.update(user_map)
        except Exception as exc:
            warnings.append(_warning("pae_index_map_load_failed", str(exc)))

    template_row: Optional[SiteRow] = None
    p2rank_row: Optional[SiteRow] = None

    template_mode_enabled = mode in {"template", "auto", "consensus"}
    p2rank_mode_enabled = mode in {"p2rank", "auto", "consensus"}
    resolved_template_spec = template_spec
    if mode == "auto" and not resolved_template_spec:
        resolved_template_spec = "auto"

    if template_mode_enabled and resolved_template_spec:
        template_path, template_selection, sel_warnings = _resolve_template_path(
            resolved_template_spec, af_structure, args, is_batch=is_batch
        )
        warnings.extend(sel_warnings)
        if template_path is not None:
            try:
                template_row, template_details = _template_mode_row(
                    af_structure=af_structure,
                    af_path=af_path,
                    template_path=template_path,
                    pae_matrix=pae_matrix,
                    pae_index_map=pae_index_map,
                    args=args,
                    run_out_dir=run_out_dir,
                )
                alignment_details = {
                    "pass1_rmsd": template_details["pass1_rmsd"],
                    "pass2_rmsd": template_details["pass2_rmsd"],
                    "tm_score": template_details["tm_score"],
                    "n_aligned": template_details["n_aligned"],
                }
                if template_row.has_steric_clash:
                    if template_row.clash_count is not None and template_row.clash_count > args.clash_max_pairs:
                        warnings.append(
                            _warning(
                                "excessive_clashes_allowed",
                                (
                                    f"Clashes exceed threshold but were allowed by --allow-clashes: "
                                    f"{template_row.clash_count} > {args.clash_max_pairs}"
                                ),
                            )
                        )
                    else:
                        warnings.append(
                            _warning(
                                "steric_clash_detected",
                                (
                                    f"Detected steric clashes in transferred ligand: "
                                    f"clash_count={template_row.clash_count}, "
                                    f"min_distance={template_row.min_clash_distance}"
                                ),
                            )
                        )
            except RefusalError as exc:
                warnings.append(_warning(exc.reason, str(exc)))
            except Exception as exc:
                warnings.append(_warning("template_mode_failed", str(exc)))
    elif mode == "template":
        warnings.append(_warning("template_required", "Template mode requires --template <PDB_ID|path|auto>."))

    if p2rank_mode_enabled:
        try:
            p2rank_row, p2rank_details = _p2rank_mode_row(
                af_structure=af_structure,
                af_path=af_path,
                pae_matrix=pae_matrix,
                pae_index_map=pae_index_map,
                args=args,
                run_out_dir=run_out_dir,
            )
        except RefusalError as exc:
            warnings.append(_warning(exc.reason, str(exc)))
        except Exception as exc:
            warnings.append(_warning("p2rank_mode_failed", str(exc)))

    if mode == "template":
        rows = [template_row] if template_row is not None else []
    elif mode == "p2rank":
        rows = [p2rank_row] if p2rank_row is not None else []
    else:
        rows = reconcile(
            template_row,
            p2rank_row,
            distance_threshold=args.consensus_distance_threshold,
            jaccard_threshold=args.consensus_jaccard_threshold,
            emit_weak_consensus=not args.consensus_require_and,
            min_p2rank_probability_for_consensus=args.min_p2rank_probability,
        )

    sidecar = {
        "inputs": {"af": str(af_path), "template": template_spec, "mode": mode},
        "resolved_config": {
            "min_tm_score": args.min_tm_score,
            "min_aligned_residues": args.min_aligned_residues,
            "box_buffer": args.box_buffer,
            "box_min_size": args.box_min_size,
            "pocket_contact_radius": args.pocket_contact_radius,
            "consensus_distance_threshold": args.consensus_distance_threshold,
            "consensus_jaccard_threshold": args.consensus_jaccard_threshold,
            "consensus_require_and": args.consensus_require_and,
            "min_p2rank_probability": args.min_p2rank_probability,
            "pae_threshold": args.pae_threshold,
            "clash_distance": args.clash_distance,
            "clash_max_pairs": args.clash_max_pairs,
            "allow_clashes": args.allow_clashes,
            "p2rank_binary": args.p2rank_binary,
            "p2rank_profile": args.p2rank_profile,
            "pae_index_map_file": str(args.pae_index_map) if args.pae_index_map else None,
            "write_transferred_ligand": args.write_transferred_ligand,
        },
        "template": template_details,
        "template_selection": template_selection,
        "alignment": alignment_details,
        "p2rank": p2rank_details,
        "consensus": {"output_site_ids": [row.site_id for row in rows]},
        "output_rows": [row.to_dict() for row in rows],
        "versions": {
            "aposight": _safe_version("aposight"),
            "biotite": _safe_version("biotite"),
            "tmtools": _safe_version("tmtools"),
            "numpy": _safe_version("numpy"),
            "pandas": _safe_version("pandas"),
            "p2rank_binary": args.p2rank_binary,
            "p2rank_found": bool(shutil.which(args.p2rank_binary)),
        },
        "warnings": warnings,
    }

    exit_code = 0 if rows else 1
    if exit_code != 0 and not warnings:
        sidecar["warnings"] = [_warning("no_output_rows", f"No output rows generated for target {target_id}.")]
    return rows, sidecar, exit_code


def _write_run_outputs(rows: List[SiteRow], sidecar: Dict[str, Any], af_path: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    if rows:
        csv_path = out_dir / f"{af_path.stem}_sites.csv"
        excel_path = out_dir / f"{af_path.stem}_sites.xlsx"
        write_csv(rows, csv_path)
        write_excel(rows, excel_path)
        print(f"Wrote {len(rows)} site rows to {csv_path}")
    sidecar_path = out_dir / f"{af_path.stem}_sidecar.json"
    write_sidecar(sidecar, sidecar_path)
    print(f"Wrote sidecar to {sidecar_path}")


def _read_manifest_rows(manifest_path: Path) -> List[Dict[str, str]]:
    with open(manifest_path, "r", encoding="utf-8") as fh:
        sample = fh.read(2048)
        fh.seek(0)
        delimiter = "\t" if "\t" in sample else ","
        reader = csv.DictReader(fh, delimiter=delimiter)
        return [dict(row) for row in reader]


def main():
    args = parse_args()
    if args.command == "run":
        print(f"Running aposight in {args.mode} mode on {args.af}")
        rows, sidecar, code = _single_run(
            af_path=args.af,
            template_spec=args.template,
            mode=args.mode,
            args=args,
            is_batch=False,
            run_out_dir=args.out,
        )
        _write_run_outputs(rows, sidecar, args.af, args.out)
        return code

    if args.command == "batch":
        print(f"Batch mode with manifest {args.manifest}")
        args.out.mkdir(parents=True, exist_ok=True)
        merged_rows: List[SiteRow] = []
        run_log: List[Dict[str, Any]] = []
        failed = 0

        manifest_rows = _read_manifest_rows(args.manifest)
        for i, item in enumerate(manifest_rows, start=1):
            af_path = Path(item.get("af_path", "")).expanduser()
            template_spec = item.get("template") or item.get("template_id") or None
            mode = item.get("mode") or args.mode
            ligand = item.get("ligand")
            if ligand:
                args.ligand = ligand

            if not af_path.exists():
                failed += 1
                run_log.append({"row": i, "af_path": str(af_path), "status": "failed", "reason": "af_path_missing"})
                continue

            print(f"[{i}/{len(manifest_rows)}] {af_path} mode={mode} template={template_spec}")
            rows, sidecar, code = _single_run(
                af_path=af_path,
                template_spec=template_spec,
                mode=mode,
                args=args,
                is_batch=True,
                run_out_dir=args.out,
            )
            _write_run_outputs(rows, sidecar, af_path, args.out)
            merged_rows.extend(rows)
            if code != 0:
                failed += 1
                run_log.append({"row": i, "af_path": str(af_path), "status": "failed", "warnings": sidecar.get("warnings", [])})
            else:
                run_log.append({"row": i, "af_path": str(af_path), "status": "ok", "n_rows": len(rows)})

        if merged_rows:
            merged_csv = args.out / "batch_sites.csv"
            merged_xlsx = args.out / "batch_sites.xlsx"
            write_csv(merged_rows, merged_csv)
            write_excel(merged_rows, merged_xlsx)
            print(f"Wrote merged batch outputs to {merged_csv} and {merged_xlsx}")
        run_log_path = args.out / "batch_run_log.json"
        with open(run_log_path, "w", encoding="utf-8") as fh:
            json.dump(run_log, fh, indent=2)
        print(f"Wrote batch run log to {run_log_path}")
        return 1 if failed else 0

    if args.command == "search-template":
        af_structure = _load_af_structure(args.af)
        seq = _extract_af_sequence(af_structure)
        shortlist = search_templates(seq, top_k=args.top, identity_cutoff=0.3)
        if args.strict:
            selected = _prompt_template_selection(shortlist)
            if selected is None:
                selection = SelectionResult(
                    decision="strict_requires_tty" if not sys.stdin.isatty() else "user_aborted",
                    selected_pdb_id=None,
                    shortlist=shortlist,
                )
            else:
                selection = SelectionResult(
                    decision="user_selected",
                    selected_pdb_id=selected.pdb_id,
                    shortlist=shortlist,
                )
        else:
            selection = decide(
                shortlist,
                identity_floor=args.identity_floor,
                separation_gap=args.separation_gap,
                strict=False,
                is_batch=False,
            )
        print(f"Template shortlist for {args.af} (top {args.top}):")
        for idx, hit in enumerate(shortlist, start=1):
            print(
                f"{idx:>2}. {hit.pdb_id}  seq_identity={hit.seq_identity:.3f}  "
                f"resolution={hit.resolution:.2f}  ligand={hit.ligand_id}  drug_like={hit.ligand_is_drug_like}"
            )
        print(
            f"Decision: {selection.decision}; selected={selection.selected_pdb_id if selection.selected_pdb_id else 'none'}"
        )
        return 0

    if args.command == "benchmark":
        report = _run_benchmark_table(args.input, args.name)
        print(f"Benchmark: {report['name']}")
        print(f"Targets: {report['n_targets']}")
        print(f"Mean center distance: {report['mean_center_distance']:.3f} A")
        print(f"Median center distance: {report['median_center_distance']:.3f} A")
        print(f"Recovery <= 2 A: {report['recovery_le_2A']:.3%}")
        print(f"Recovery <= 3 A: {report['recovery_le_3A']:.3%}")
        print(f"Recovery <= 5 A: {report['recovery_le_5A']:.3%}")
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with open(args.out, "w", encoding="utf-8") as fh:
                json.dump(report, fh, indent=2)
            print(f"Wrote benchmark report to {args.out}")
        return 0

    if args.command == "assess":
        import logging

        from aposight.assess import find_alphafold_directories, run_assessment

        if args.verbose:
            logging.getLogger().setLevel(logging.DEBUG)

        base_dir = Path(args.target_dir).resolve()

        if args.process_all:
            af_dirs = find_alphafold_directories(base_dir)
            if not af_dirs:
                print(f"No AlphaFold directories found under {base_dir}")
                return 1

            print(f"Found {len(af_dirs)} AlphaFold directories")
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
            print(f"Processed {success_count}/{len(af_dirs)} directories successfully")
            return 0 if success_count == len(af_dirs) else 1

        out_dir = Path(args.output_dir) if args.output_dir else base_dir / "assessment_output"
        result = run_assessment(
            target_dir=base_dir,
            output_dir=out_dir,
            select_model=args.select_model,
            selected_rank=args.selected_rank,
            generate_3d=args.generate_3d,
            top_n=args.top_n,
        )
        return 0 if result is not None else 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
