from aposight.template.search import search_templates


class _MockResponse:
    def __init__(self, payload, status_code=200):
        self._payload = payload
        self.status_code = status_code

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        return self._payload


def test_search_templates_uses_rcsb_metadata(monkeypatch):
    def _mock_post(url, json=None, timeout=None):
        return _MockResponse(
            {
                "result_set": [
                    {
                        "identifier": "1ABC_1",
                        "score": 0.91,
                        "services": [
                            {
                                "nodes": [
                                    {
                                        "matching_context": [
                                            {"sequence_identity": 0.91, "evalue": 1e-30}
                                        ]
                                    }
                                ]
                            }
                        ],
                    },
                    {
                        "identifier": "2DEF_1",
                        "score": 0.75,
                        "services": [
                            {
                                "nodes": [
                                    {
                                        "matching_context": [
                                            {"sequence_identity": 0.75, "evalue": 1e-12}
                                        ]
                                    }
                                ]
                            }
                        ],
                    },
                ]
            }
        )

    def _mock_get(url, timeout=None):
        lower = url.lower()
        if "/core/entry/1abc" in lower:
            return _MockResponse(
                {
                    "rcsb_entry_info": {"resolution_combined": [1.8]},
                    "rcsb_entry_container_identifiers": {"non_polymer_entity_ids": ["1", "2"]},
                }
            )
        if "/core/entry/2def" in lower:
            return _MockResponse(
                {
                    "rcsb_entry_info": {"resolution_combined": [2.5]},
                    "rcsb_entry_container_identifiers": {"non_polymer_entity_ids": ["1"]},
                }
            )
        if "/core/nonpolymer_entity/1abc/1" in lower:
            return _MockResponse({"pdbx_entity_nonpoly": {"comp_id": "HOH"}})
        if "/core/nonpolymer_entity/1abc/2" in lower:
            return _MockResponse({"pdbx_entity_nonpoly": {"comp_id": "ATP"}})
        if "/core/nonpolymer_entity/2def/1" in lower:
            return _MockResponse({"pdbx_entity_nonpoly": {"comp_id": "GOL"}})
        raise RuntimeError(f"Unexpected URL in test: {url}")

    monkeypatch.setattr("aposight.template.search.requests.post", _mock_post)
    monkeypatch.setattr("aposight.template.search.requests.get", _mock_get)

    hits = search_templates("ACDEFGHIK", top_k=2, identity_cutoff=0.3)
    assert len(hits) == 2

    top = hits[0]
    assert top.pdb_id == "1ABC"
    assert top.seq_identity == 0.91
    assert top.ligand_id == "ATP"
    assert top.ligand_is_drug_like is True


def test_search_templates_skips_entries_without_ligands(monkeypatch):
    def _mock_post(url, json=None, timeout=None):
        return _MockResponse({"result_set": [{"identifier": "1ABC_1", "score": 0.9}]})

    def _mock_get(url, timeout=None):
        if "/core/entry/1abc" in url.lower():
            return _MockResponse(
                {
                    "rcsb_entry_info": {"resolution_combined": [2.0]},
                    "rcsb_entry_container_identifiers": {"non_polymer_entity_ids": []},
                }
            )
        raise RuntimeError(f"Unexpected URL in test: {url}")

    monkeypatch.setattr("aposight.template.search.requests.post", _mock_post)
    monkeypatch.setattr("aposight.template.search.requests.get", _mock_get)

    hits = search_templates("ACDEFGHIK", top_k=3, identity_cutoff=0.3)
    assert hits == []
