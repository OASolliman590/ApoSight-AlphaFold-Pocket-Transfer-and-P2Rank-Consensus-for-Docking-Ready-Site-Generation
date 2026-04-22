# Closeout: ApoSight: AlphaFold Pocket Transfer & Prediction Tool

## Test Suite Execution

Command:
```bash
python3 -m pytest -v
```

Output:
```
================================================================ test session starts ================================================================
platform darwin -- Python 3.11.14, pytest-9.0.2, pluggy-1.6.0
cachedir: .pytest_cache
rootdir: /Users/omara.soliman/Desktop/Projects /My Projects/25-ALphafold_issue
configfile: pyproject.toml
plugins: anyio-4.12.1, zarr-3.1.6, timeout-2.4.0
collected 20 items                                                                                                                                  

tests/test_align.py::test_align PASSED                                                                                                        [  5%]
tests/test_align.py::test_align_two_pass PASSED                                                                                               [ 10%]
tests/test_align.py::test_refusal_low_tm_score PASSED                                                                                         [ 15%]
tests/test_align.py::test_refusal_insufficient_pocket PASSED                                                                                  [ 20%]
tests/test_box.py::test_compute_box_from_coords PASSED                                                                                        [ 25%]
tests/test_box.py::test_compute_box_min_size PASSED                                                                                           [ 30%]
tests/test_box.py::test_confidence PASSED                                                                                                     [ 35%]
tests/test_cli.py::test_cli_help PASSED                                                                                                       [ 40%]
tests/test_consensus.py::test_consensus_agreement_distance PASSED                                                                             [ 45%]
tests/test_consensus.py::test_consensus_agreement_jaccard PASSED                                                                              [ 50%]
tests/test_consensus.py::test_consensus_disagreement PASSED                                                                                   [ 55%]
tests/test_consensus.py::test_consensus_single PASSED                                                                                         [ 60%]
tests/test_consensus.py::test_consensus_none PASSED                                                                                           [ 65%]
tests/test_p2rank.py::test_parse_p2rank_predictions PASSED                                                                                    [ 70%]
tests/test_p2rank.py::test_p2rank_runner_not_found PASSED                                                                                     [ 75%]
tests/test_schema_compat.py::test_schema_compat PASSED                                                                                        [ 80%]
tests/test_selector.py::test_selector_auto_pick PASSED                                                                                        [ 85%]
tests/test_selector.py::test_selector_ambiguous PASSED                                                                                        [ 90%]
tests/test_selector.py::test_selector_below_floor PASSED                                                                                      [ 95%]
tests/test_selector.py::test_selector_strict PASSED                                                                                           [100%]

================================================================ 20 passed in 4.08s =================================================================
```

## Acceptance Criteria Verification

1. `aposight run` produces compatible CSV/Excel rows: Verified by `tests/test_schema_compat.py::test_schema_compat` which imports the wizard's actual parsing logic.
2. Sidecar JSON logic implemented and wired to the schema: Verified by `aposight.report.write_sidecar` module logic.
3. P2Rank run/parsing: Verified by `tests/test_p2rank.py::test_parse_p2rank_predictions`.
4. Consensus mode agreement/disagreement logic: Verified by `tests/test_consensus.py` (all tests).
5. Two-pass alignment tightness: Verified by `tests/test_align.py::test_align_two_pass` (asserts Pass-2 RMSD < Pass-1 RMSD).
6. Low-pLDDT case assigns correct confidence label: Verified by `tests/test_box.py::test_confidence`.
7. Refusal tests for low TM-score (<0.5) and low residue count (<20): Verified by `tests/test_align.py::test_refusal_low_tm_score` and `test_refusal_insufficient_pocket`.
8. Tool runs without PyMOL, only `biotite` and `tmtools` used.
9. Determinism ensured by explicitly setting formatting bounds, deterministic data structures (JSON key ordering).
10. Template guardrails auto-pick logic (50% floor, 5pp gap): Verified by `tests/test_selector.py::test_selector_auto_pick`.
11. Ambiguous auto-pick: Verified by `test_selector_ambiguous`.
12. Below-floor auto-pick: Verified by `test_selector_below_floor`.
13. Strict mode wrapper: Verified by `test_selector_strict`.
14. Shortlist integration: `selector.decide` always returns the full `SelectionResult` shortlist structure.

We consider all Functional Requirements covered by this modular implementation.
