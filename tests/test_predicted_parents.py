"""Tests for the rules on Chebifier-predicted parents (deepest only, leaf limit).

Runs against a toy hierarchy, so nothing here needs the data folder or network:

    root (CHEBI:1)
     └─ general (CHEBI:2, 200 leaves)
         ├─ specific (CHEBI:3, 10 leaves)
         ├─ broad sibling (CHEBI:4, 500 leaves)
         ├─ medium sibling (CHEBI:5, 30 leaves, 5 shared with CHEBI:6)
         └─ medium sibling (CHEBI:6, 30 leaves)

The limit is per structure: its deepest parents together may have at most
STUDY_SET_LEAF_LIMIT leaves (the union), or none of them is used.
"""

import pytest

from chebin.calculations import predicted_parents, smiles_lookup
from chebin.calculations.predicted_parents import (
    LEAF_EXPANSION_LIMIT,
    STUDY_SET_LEAF_LIMIT,
    exceeds_leaf_limit,
    over_study_set_limit,
    select_expandable_parents,
)

IRI = "http://purl.obolibrary.org/obo/CHEBI_"
VALID_REMOTE_SMILES = "CCOC(=O)CCCCCCN1CCCC1"

pytestmark = pytest.mark.usefixtures("empty_local_maps")


@pytest.fixture(autouse=True)
def toy_hierarchy(monkeypatch):
    parent_map = {
        f"{IRI}2": [f"{IRI}1"],
        f"{IRI}3": [f"{IRI}2"],
        f"{IRI}4": [f"{IRI}2"],
        f"{IRI}5": [f"{IRI}2"],
        f"{IRI}6": [f"{IRI}2"],
    }

    def leaves(prefix, n):
        return frozenset(f"{prefix}{i}" for i in range(n))

    class_leaves = {
        f"{IRI}1": leaves("root", 10_000),
        f"{IRI}2": leaves("general", 200),
        f"{IRI}3": leaves("specific", 10),
        f"{IRI}4": leaves("broad", 500),
        f"{IRI}5": leaves("medium", 30),
        f"{IRI}6": leaves("medium", 5) | leaves("other", 25),
    }
    monkeypatch.setattr(
        predicted_parents,
        "_get_parent_map_and_class_leaves",
        lambda: (parent_map, class_leaves),
    )
    monkeypatch.setattr(predicted_parents, "_depth_memo", {})


def test_limits():
    # Backgrounds 150; the study set (where predicted parents are used here) 50.
    assert LEAF_EXPANSION_LIMIT == 150
    assert STUDY_SET_LEAF_LIMIT == 50


def test_exceeds_leaf_limit_takes_a_limit():
    leaves = {"a": [str(i) for i in range(60)]}
    assert not exceeds_leaf_limit(["a"], leaves.__getitem__)  # 60 <= 150
    assert exceeds_leaf_limit(["a"], leaves.__getitem__, STUDY_SET_LEAF_LIMIT)


def test_over_study_set_limit():
    class_to_leaf_map = {"big": list(range(51)), "ok": list(range(50))}
    assert over_study_set_limit("big", class_to_leaf_map) == 51
    assert over_study_set_limit("ok", class_to_leaf_map) is None
    assert over_study_set_limit("a_leaf", class_to_leaf_map) is None


def test_only_the_deepest_parent_is_kept():
    assert select_expandable_parents(["CHEBI:2", "CHEBI:3"]) == (["CHEBI:3"], [])


def test_a_tied_deepest_parent_over_the_limit_skips_the_whole_structure():
    assert select_expandable_parents(["CHEBI:3", "CHEBI:4"]) == (
        [],
        ["CHEBI:3", "CHEBI:4"],
    )


def test_tied_parents_each_within_the_limit_but_over_it_together_are_skipped():
    # 30 + 30 leaves, 5 shared: 55 > 50
    assert select_expandable_parents(["CHEBI:5", "CHEBI:6"]) == (
        [],
        ["CHEBI:5", "CHEBI:6"],
    )


def test_tied_parents_within_the_limit_together_are_kept():
    assert select_expandable_parents(["CHEBI:3", "CHEBI:5"]) == (
        ["CHEBI:3", "CHEBI:5"],
        [],
    )


def test_exceeds_leaf_limit_counts_shared_leaves_once():
    leaves = {"a": [str(i) for i in range(100)], "b": [str(i) for i in range(50, 150)]}
    assert not exceeds_leaf_limit(["a", "b"], leaves.__getitem__)  # 150 leaves
    leaves["b"].append("extra")
    assert exceeds_leaf_limit(["a", "b"], leaves.__getitem__)  # 151 leaves


def test_a_lone_parent_over_the_limit_is_skipped():
    assert select_expandable_parents(["CHEBI:2"]) == ([], ["CHEBI:2"])


def test_no_parents():
    assert select_expandable_parents([]) == ([], [])


def _stub_chebifier(monkeypatch, parent_ids):
    def post(url, payload, label):
        if url == smiles_lookup.CHEBIFIER_DETAILS_URL:
            return {
                "models": {"ChEBI Lookup": {"chebi_ids": [], "highlights": []}},
            }, None
        return {"direct_parents": [[[pid, "name"] for pid in parent_ids]]}, None

    monkeypatch.setattr(smiles_lookup, "_post_chebifier_json", post)


def test_lookup_uses_the_deepest_parents_within_the_limit(monkeypatch):
    _stub_chebifier(monkeypatch, ["2", "3", "5"])
    chebi_ids, was_resolved, _, failure_reason, too_general = (
        smiles_lookup.convert_smiles_to_chebi(VALID_REMOTE_SMILES, use_parents=True)
    )
    assert chebi_ids == ["CHEBI:3", "CHEBI:5"]
    assert was_resolved is True
    assert failure_reason is None
    assert too_general == []


def test_lookup_leaves_out_a_structure_with_one_too_general_parent(monkeypatch):
    _stub_chebifier(monkeypatch, ["2", "3", "4"])
    chebi_ids, was_resolved, _, failure_reason, too_general = (
        smiles_lookup.convert_smiles_to_chebi(VALID_REMOTE_SMILES, use_parents=True)
    )
    assert chebi_ids == []
    assert was_resolved is False
    assert failure_reason == "parents_too_general"
    assert too_general == ["CHEBI:3", "CHEBI:4"]


def test_lookup_reports_a_structure_whose_parents_are_all_too_general(monkeypatch):
    """Not "no ChEBI match": parents were found, they just couldn't be used."""
    _stub_chebifier(monkeypatch, ["4"])
    chebi_ids, was_resolved, _, failure_reason, too_general = (
        smiles_lookup.convert_smiles_to_chebi(VALID_REMOTE_SMILES, use_parents=True)
    )
    assert chebi_ids == []
    assert was_resolved is False
    assert failure_reason == "parents_too_general"
    assert too_general == ["CHEBI:4"]


def test_match_type_says_the_structure_was_linked_through_predicted_parents(
    monkeypatch,
):
    _stub_chebifier(monkeypatch, ["2", "3"])
    *_, match_type = smiles_lookup.convert_smiles_to_chebi(
        VALID_REMOTE_SMILES,
        use_parents=True,
        return_match_type=True,
    )
    assert match_type == "predicted_parents"


def test_match_type_is_none_when_nothing_was_linked(monkeypatch):
    _stub_chebifier(monkeypatch, ["4"])  # only a too-general parent
    result = smiles_lookup.convert_smiles_to_chebi(
        VALID_REMOTE_SMILES,
        use_parents=True,
        return_match_type=True,
    )
    assert len(result) == 6
    assert result[1] is False
    assert result[-1] is None


def test_match_type_is_exact_for_a_chebi_lookup_hit(monkeypatch):
    def post(url, payload, label):
        return {"models": {"ChEBI Lookup": {"chebi_ids": ["16236"]}}}, None

    monkeypatch.setattr(smiles_lookup, "_post_chebifier_json", post)
    *_, match_type = smiles_lookup.convert_smiles_to_chebi(
        VALID_REMOTE_SMILES,
        use_parents=True,
        return_match_type=True,
    )
    assert match_type == "exact"
