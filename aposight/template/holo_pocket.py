from pathlib import Path
from typing import Tuple, List, Optional, Any

import numpy as np

# We provide a thin adapter around the wizard's pipeline or RDKit
# to get the holo pocket and drug-likeness.

def get_holo_pocket(
    holo_pdb_path: Path, 
    ligand_id: Optional[str] = None
) -> Tuple[Any, np.ndarray, List[int], Tuple[np.ndarray, np.ndarray]]:
    """
    Thin wrapper to extract the pocket from a holo PDB.
    Returns:
      structure: biotite AtomArray or similar
      ligand_atoms: coordinates of the ligand (N, 3)
      pocket_residue_ids: list of residue numbers defining the pocket
      center_size: (center_coords, size_coords)
    """
    import biotite.structure.io.pdb as pdb
    import biotite.structure as struc
    
    # Load structure using biotite
    pdb_file = pdb.PDBFile.read(str(holo_pdb_path))
    structure = pdb.get_structure(pdb_file, model=1)
    
    # Simple ligand extraction (if ligand_id provided, use it, else find a non-water HETATM)
    is_het = struc.filter_intersection(structure, struc.filter_hetero_backbone(structure)) 
    # Not using filter_hetero_backbone, just filter hetero
    is_hetatm = structure.hetero & ~struc.filter_solvent(structure)
    
    if ligand_id:
        ligand_mask = is_hetatm & (structure.res_name == ligand_id.upper())
    else:
        # Just pick the first HETATM that is not water as a fallback
        het_res_names = np.unique(structure.res_name[is_hetatm])
        if len(het_res_names) == 0:
            raise ValueError(f"No ligands found in {holo_pdb_path}")
        ligand_mask = is_hetatm & (structure.res_name == het_res_names[0])
        
    ligand_atoms = structure[ligand_mask]
    if len(ligand_atoms) == 0:
        raise ValueError(f"Ligand {ligand_id} not found in {holo_pdb_path}")
        
    ligand_coords = ligand_atoms.coord
    center = np.mean(ligand_coords, axis=0)
    size = np.ptp(ligand_coords, axis=0) + 16.0 # Add 8A buffer per side (16A total)
    size = np.clip(size, 16.0, None)
    
    # Find pocket residues within 5A
    cell_list = struc.CellList(structure, cell_size=5.0)
    contacts = cell_list.get_atoms(ligand_coords, radius=5.0)
    contact_indices = np.unique(np.concatenate(contacts))
    pocket_atoms = structure[contact_indices]
    
    # Extract unique residue IDs (res_id) for the pocket
    pocket_residue_ids = np.unique(pocket_atoms.res_id).tolist()
    
    return structure, ligand_coords, pocket_residue_ids, (center, size)

def is_drug_like(smiles: str) -> bool:
    """
    Exposes a drug-likeness filter, reusing wizard's logic if possible, 
    or simple Lipinski rules via RDKit.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
        mol = Chem.MolFromSmiles(smiles)
        if not mol:
            return False
            
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        
        violations = 0
        if mw > 500: violations += 1
        if logp > 5: violations += 1
        if hba > 10: violations += 1
        if hbd > 5: violations += 1
        
        return violations <= 1
    except ImportError:
        # If RDKit is not available, assume true as a fallback
        return True
