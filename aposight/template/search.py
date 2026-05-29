from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple
import requests

from .holo_pocket import is_drug_like_resname

RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_DATA_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
RCSB_DATA_NONPOLY_URL = "https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{entity_id}"
SEARCH_TIMEOUT = 20
DATA_TIMEOUT = 20

@dataclass
class TemplateCandidate:
    pdb_id: str
    seq_identity: float
    e_value: float
    resolution: float
    ligand_id: str
    ligand_is_drug_like: bool


def _safe_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _extract_seq_metrics(hit: Dict[str, Any]) -> Tuple[Optional[float], Optional[float]]:
    """
    Extract sequence identity and E-value from a Search API result.
    We try official matching-context metadata first and then fall back.
    """
    for service in hit.get("services", []) or []:
        for node in service.get("nodes", []) or []:
            contexts = node.get("matching_context") or node.get("match_context") or []
            for ctx in contexts:
                seq_identity = ctx.get("sequence_identity")
                e_value = ctx.get("evalue")
                if seq_identity is not None or e_value is not None:
                    return (
                        _safe_float(seq_identity, default=0.0) if seq_identity is not None else None,
                        _safe_float(e_value, default=0.0) if e_value is not None else None,
                    )
    return None, None


def _fetch_entry_data(pdb_id: str) -> Tuple[float, List[str]]:
    """
    Return (best_resolution, non_polymer_entity_ids).
    """
    url = RCSB_DATA_ENTRY_URL.format(pdb_id=pdb_id.lower())
    response = requests.get(url, timeout=DATA_TIMEOUT)
    response.raise_for_status()
    data = response.json()

    entry_info = data.get("rcsb_entry_info", {}) or {}
    resolution_values = entry_info.get("resolution_combined") or []
    if resolution_values:
        resolution = min(_safe_float(v, default=99.0) for v in resolution_values)
    else:
        resolution = 99.0

    container_ids = data.get("rcsb_entry_container_identifiers", {}) or {}
    non_poly_ids = container_ids.get("non_polymer_entity_ids") or []
    non_poly_ids = [str(x) for x in non_poly_ids if x is not None]
    return resolution, non_poly_ids


def _fetch_nonpoly_comp_id(pdb_id: str, entity_id: str) -> Optional[str]:
    """
    Fetch non-polymer entity metadata and return chem comp ID if present.
    """
    url = RCSB_DATA_NONPOLY_URL.format(pdb_id=pdb_id.lower(), entity_id=entity_id)
    response = requests.get(url, timeout=DATA_TIMEOUT)
    response.raise_for_status()
    data = response.json()

    direct = data.get("pdbx_entity_nonpoly", {}) or {}
    comp_id = direct.get("comp_id")
    if comp_id:
        return str(comp_id).upper()

    ids = data.get("rcsb_nonpolymer_entity_container_identifiers", {}) or {}
    comp_id = ids.get("nonpolymer_comp_id")
    if comp_id:
        return str(comp_id).upper()

    chem = data.get("chem_comp", {}) or {}
    comp_id = chem.get("id")
    if comp_id:
        return str(comp_id).upper()

    return None


def _choose_ligand_for_entry(pdb_id: str, non_poly_ids: List[str]) -> Tuple[Optional[str], bool]:
    """
    Pick the best ligand-like non-polymer entity.
    Prefer drug-like residues by CCD code heuristics.
    """
    ligands: List[str] = []
    for entity_id in non_poly_ids:
        try:
            comp_id = _fetch_nonpoly_comp_id(pdb_id, entity_id)
        except Exception:
            continue
        if comp_id:
            ligands.append(comp_id)

    if not ligands:
        return None, False

    for comp_id in ligands:
        if is_drug_like_resname(comp_id):
            return comp_id, True
    return ligands[0], False


def search_templates(
    sequence: str, 
    top_k: int = 5,
    identity_cutoff: float = 0.3
) -> List[TemplateCandidate]:
    """
    Search RCSB PDB for homologous structures containing drug-like ligands.
    """
    if not sequence:
        return []

    query = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 0.001,
                "identity_cutoff": identity_cutoff,
                "sequence_type": "protein",
                "value": sequence
            }
        },
        "request_options": {
            "scoring_strategy": "sequence",
            # Needed to expose sequence matching context (identity/e-value).
            "results_verbosity": "verbose",
        },
        "return_type": "polymer_entity"
    }

    try:
        response = requests.post(RCSB_SEARCH_URL, json=query, timeout=SEARCH_TIMEOUT)
        response.raise_for_status()
        data = response.json()
        result_set = data.get("result_set", [])

        candidates: List[TemplateCandidate] = []
        seen = set()
        # Pull extra hits because some candidates may have no suitable non-polymer ligand.
        max_hits = max(top_k * 4, 12)
        for item in result_set[:max_hits]:
            identifier = str(item.get("identifier", ""))
            if not identifier:
                continue
            pdb_id = identifier.split("_")[0].upper()
            if len(pdb_id) != 4 or pdb_id in seen:
                continue
            seen.add(pdb_id)

            seq_identity, e_value = _extract_seq_metrics(item)
            if seq_identity is None:
                # Fallback: Search API always provides score in result_set.
                seq_identity = min(max(_safe_float(item.get("score"), default=0.0), 0.0), 1.0)
            if e_value is None:
                e_value = _safe_float(item.get("evalue"), default=1.0)

            try:
                resolution, non_poly_ids = _fetch_entry_data(pdb_id)
            except Exception:
                continue

            if not non_poly_ids:
                continue

            ligand_id, ligand_is_drug_like = _choose_ligand_for_entry(pdb_id, non_poly_ids)
            if not ligand_id:
                continue

            candidates.append(
                TemplateCandidate(
                    pdb_id=pdb_id,
                    seq_identity=float(seq_identity),
                    e_value=float(e_value),
                    resolution=float(resolution),
                    ligand_id=ligand_id,
                    ligand_is_drug_like=ligand_is_drug_like,
                )
            )
            if len(candidates) >= top_k * 2:
                break

        candidates.sort(
            key=lambda c: (
                -c.seq_identity,
                # Prefer drug-like ligands, then better resolution.
                0 if c.ligand_is_drug_like else 1,
                c.resolution,
                c.pdb_id,
            )
        )
        return candidates[:top_k]
    except Exception:
        return []
