import json
from pathlib import Path
from typing import Dict, Any

def write_sidecar(data: Dict[str, Any], out_path: Path):
    """
    Write the sidecar JSON file with deterministic key order.
    """
    # Key order: inputs, resolved_config, template, template_selection, alignment, p2rank, consensus, output_rows, versions, warnings
    ordered_keys = [
        "inputs",
        "resolved_config",
        "template",
        "template_selection",
        "alignment",
        "p2rank",
        "consensus",
        "output_rows",
        "versions",
        "warnings"
    ]
    
    ordered_data = {}
    for key in ordered_keys:
        if key in data:
            ordered_data[key] = data[key]
            
    # Add any remaining keys at the end
    for key, value in data.items():
        if key not in ordered_data:
            ordered_data[key] = value
            
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(ordered_data, f, indent=2, sort_keys=False) # sort_keys=False to preserve ordered_keys
