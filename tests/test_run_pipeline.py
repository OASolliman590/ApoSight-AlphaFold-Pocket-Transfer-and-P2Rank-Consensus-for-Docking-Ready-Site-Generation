from argparse import Namespace
from pathlib import Path

from aposight.cli import _single_run
from aposight.schema import SiteRow


def _args(**overrides):
    base = {
        "strict": False,
        "identity_floor": 0.5,
        "separation_gap": 0.05,
        "search_top_k": 5,
        "ligand": None,
        "pocket_contact_radius": 5.0,
        "min_aligned_residues": 20,
        "min_tm_score": 0.7,
        "box_buffer": 8.0,
        "box_min_size": 16.0,
        "pae_threshold": 10.0,
        "clash_distance": 1.5,
        "clash_max_pairs": 5,
        "allow_clashes": False,
        "p2rank_binary": "prank",
        "p2rank_profile": "alphafold",
        "pae_index_map": None,
        "write_transferred_ligand": True,
        "out": Path("."),
        "consensus_distance_threshold": 5.0,
        "consensus_jaccard_threshold": 0.5,
        "consensus_require_and": False,
        "min_p2rank_probability": 0.3,
    }
    base.update(overrides)
    return Namespace(**base)


def _row(site_id: str, source_mode: str, center_x: float, pocket_residues: str, p2rank_probability=None):
    return SiteRow(
        pdb_id="TargetA",
        center_x=center_x,
        center_y=0.0,
        center_z=0.0,
        size_x=20.0,
        size_y=20.0,
        size_z=20.0,
        site_id=site_id,
        confidence="high",
        source_mode=source_mode,
        pocket_residues=pocket_residues,
        mean_plddt=90.0,
        p2rank_probability=p2rank_probability,
    )


def test_single_run_consensus_success(monkeypatch):
    monkeypatch.setattr("aposight.cli._load_af_structure", lambda _: object())
    monkeypatch.setattr("aposight.cli._load_pae_matrix", lambda _: None)
    monkeypatch.setattr(
        "aposight.cli._resolve_template_path",
        lambda template_spec, af_structure, args, is_batch=False: (Path("/tmp/1abc.pdb"), {"decision": "explicit_user_input"}, []),
    )
    monkeypatch.setattr(
        "aposight.cli._template_mode_row",
        lambda **kwargs: (_row("template_1", "template", 0.0, "1,2,3,4"), {"tm_score": 0.8, "pass1_rmsd": 3.0, "pass2_rmsd": 1.0, "n_aligned": 25}),
    )
    monkeypatch.setattr(
        "aposight.cli._p2rank_mode_row",
        lambda **kwargs: (_row("p2rank_1", "p2rank", 4.0, "2,3,4,5", p2rank_probability=0.9), {"score": 12.0, "probability": 0.9}),
    )

    rows, sidecar, code = _single_run(
        af_path=Path("/tmp/TargetA_unrelaxed_rank_001_model.pdb"),
        template_spec="1ABC",
        mode="consensus",
        args=_args(),
        is_batch=False,
    )

    assert code == 0
    assert len(rows) == 1
    assert rows[0].site_id in {"consensus_strong", "consensus_weak"}
    assert sidecar["warnings"] == []
    assert sidecar["resolved_config"]["write_transferred_ligand"] is True


def test_single_run_template_failure_returns_nonzero(monkeypatch):
    monkeypatch.setattr("aposight.cli._load_af_structure", lambda _: object())
    monkeypatch.setattr("aposight.cli._load_pae_matrix", lambda _: None)
    monkeypatch.setattr(
        "aposight.cli._resolve_template_path",
        lambda template_spec, af_structure, args, is_batch=False: (None, None, [{"reason": "template_fetch_failed", "message": "x"}]),
    )

    rows, sidecar, code = _single_run(
        af_path=Path("/tmp/TargetA_unrelaxed_rank_001_model.pdb"),
        template_spec="1ABC",
        mode="template",
        args=_args(),
        is_batch=False,
    )

    assert code == 1
    assert rows == []
    assert sidecar["warnings"]
    assert sidecar["warnings"][0]["reason"] == "template_fetch_failed"


def test_single_run_auto_falls_back_to_p2rank(monkeypatch):
    monkeypatch.setattr("aposight.cli._load_af_structure", lambda _: object())
    monkeypatch.setattr("aposight.cli._load_pae_matrix", lambda _: None)
    monkeypatch.setattr(
        "aposight.cli._resolve_template_path",
        lambda template_spec, af_structure, args, is_batch=False: (
            None,
            {"decision": "refused_ambiguous", "selected_pdb_id": None, "shortlist": []},
            [{"reason": "template_selection_refused", "message": "x"}],
        ),
    )
    monkeypatch.setattr(
        "aposight.cli._p2rank_mode_row",
        lambda **kwargs: (_row("p2rank_1", "p2rank", 10.0, "4,5,6", p2rank_probability=0.8), {"score": 8.0, "probability": 0.8}),
    )

    rows, sidecar, code = _single_run(
        af_path=Path("/tmp/TargetA_unrelaxed_rank_001_model.pdb"),
        template_spec="auto",
        mode="auto",
        args=_args(),
        is_batch=False,
    )

    assert code == 0
    assert len(rows) == 1
    assert rows[0].site_id == "p2rank_1"
    assert any(w["reason"] == "template_selection_refused" for w in sidecar["warnings"])


def test_single_run_template_refuses_excessive_clashes(monkeypatch):
    from aposight.errors import RefusalError

    monkeypatch.setattr("aposight.cli._load_af_structure", lambda _: object())
    monkeypatch.setattr("aposight.cli._load_pae_matrix", lambda _: None)
    monkeypatch.setattr(
        "aposight.cli._resolve_template_path",
        lambda template_spec, af_structure, args, is_batch=False: (Path("/tmp/1abc.pdb"), {"decision": "explicit_user_input"}, []),
    )

    def _raise_clash(**kwargs):
        raise RefusalError("Excessive clashes in transferred ligand", reason="excessive_clashes")

    monkeypatch.setattr("aposight.cli._template_mode_row", _raise_clash)

    rows, sidecar, code = _single_run(
        af_path=Path("/tmp/TargetA_unrelaxed_rank_001_model.pdb"),
        template_spec="1ABC",
        mode="template",
        args=_args(),
        is_batch=False,
    )

    assert code == 1
    assert rows == []
    assert any(w["reason"] == "excessive_clashes" for w in sidecar["warnings"])
