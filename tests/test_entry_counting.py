"""Counting metabolites instead of leaves (own backgrounds only).

Toy hierarchy (leaves L1..L5):

    hexose (C1): L1 L2 L3          glucose (C2): L1 L2
    D-glucose is the leaf L1       other (C3): L4 L5
"""

import contextlib
import io
import json
import os

import pytest

from chebin.calculations import entry_counting
from chebin.calculations.entry_counting import (
    EntryCounting,
    _MembershipIndex,
    entry_enrichment_values,
)
from chebin.config import data_path

I = "http://purl.obolibrary.org/obo/CHEBI_"
L1, L2, L3, L4, L5 = (f"{I}{n}" for n in (1, 2, 3, 4, 5))
C1, C2, C3 = f"{I}101", f"{I}102", f"{I}103"
CLASS_TO_LEAVES = {C1: [L1, L2, L3], C2: [L1, L2], C3: [L4, L5]}
ALL_LEAVES = {L1, L2, L3, L4, L5}


@pytest.fixture(autouse=True)
def plain_names(monkeypatch):
    monkeypatch.setattr(entry_counting, "id_to_name", lambda iri: iri)


def test_a_metabolite_counts_only_where_all_its_leaves_are():
    glucose, d_glucose = frozenset({L1, L2}), frozenset({L1})
    index = _MembershipIndex([glucose, d_glucose])
    assert index.count({L1, L2, L3}) == 2  # hexose: both
    assert index.count({L1, L2}) == 2  # glucose: both
    assert index.count({L1}) == 1  # D-glucose: only D-glucose itself


def test_counts_metabolites_not_leaves():
    study = [frozenset({L1, L2}), frozenset({L4})]
    background = {
        frozenset({L1, L2}),
        frozenset({L3}),
        frozenset({L4}),
        frozenset({L5}),
    }
    results = entry_enrichment_values(
        study,
        background,
        "structural",
        [C1, C2, C3],
        [],
        CLASS_TO_LEAVES,
        {},
    )
    assert results[C2]["n_ss_annotated"] == 1  # glucose once, not twice
    assert results[C2]["n_ss_leaves"] == 2
    assert results[C1]["n_bg_annotated"] == 2
    assert results[C1]["n_bg_leaves"] == 4
    assert results[C3]["counted"] == "metabolites"


def test_classes_without_a_study_metabolite_are_not_tested():
    results = entry_enrichment_values(
        [frozenset({L1, L2})],
        {frozenset({L1, L2}), frozenset({L4})},
        "structural",
        [C1, C2, C3],
        [],
        CLASS_TO_LEAVES,
        {},
    )
    assert set(results) == {C1, C2}


def test_roles_need_all_leaves_to_have_the_role():
    role = f"{I}900"
    results = entry_enrichment_values(
        [frozenset({L1, L2}), frozenset({L1})],
        {frozenset({L1, L2}), frozenset({L1}), frozenset({L4})},
        "functional",
        [],
        [role],
        CLASS_TO_LEAVES,
        {role: [L1]},
    )
    assert results[role]["n_ss_annotated"] == 1
    assert results[role]["hierarchy"] == "role"


def _background(tmp_path, entries):
    path = tmp_path / "bg.json"
    path.write_text(
        json.dumps({"kind": "user", "narrow_leaves": [], "entries": entries}),
    )
    return str(path)


def test_same_leaves_is_the_same_metabolite_and_over_cap_is_included(tmp_path):
    path = _background(
        tmp_path,
        {
            "CCO": {"status": "ok", "leaves": [L4]},
            "CHEBI:4": {"status": "ok", "leaves": [L4]},  # same metabolite
            "CHEBI:103": {"status": "over_cap", "chebi_ids": ["CHEBI_103"]},
            "junk": {"status": "unresolved"},
        },
    )
    counting = EntryCounting(
        [[L4], [C2]],
        path,
        CLASS_TO_LEAVES,
        ALL_LEAVES,
        expand_background=True,
    )
    assert counting.n_over_cap == 1
    assert frozenset({L4, L5}) in counting.background
    # Glucose (L1, L2) wasn't in the background: added, and reported.
    assert counting.summary()["n_not_in_background"] == 1
    assert counting.summary()["n_background"] == 3
    assert counting.missing_leaves == {L1, L2}


def test_without_expanding_a_missing_metabolite_leaves_the_study_set(tmp_path):
    path = _background(tmp_path, {"x": {"status": "ok", "leaves": [L4]}})
    counting = EntryCounting(
        [[L4], [C2]],
        path,
        CLASS_TO_LEAVES,
        ALL_LEAVES,
        expand_background=False,
    )
    assert counting.flat_studyset == [L4]
    assert counting.summary()["n_background"] == 1


def test_a_background_without_entries_is_refused(tmp_path):
    path = tmp_path / "bg.json"
    path.write_text(json.dumps({"narrow_leaves": [L1]}))
    with pytest.raises(ValueError, match="own background"):
        EntryCounting([[L1]], str(path), CLASS_TO_LEAVES, ALL_LEAVES, True)


needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated data folder",
)


@needs_data
def test_metabolite_count_on_real_data(tmp_path):
    from chebin.calculations.user_background import build_user_background
    from chebin.preparing_data.wikidata.narrow_background_fishers import (
        run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
    )

    background = tmp_path / "own.json"
    build_user_background(
        ["CHEBI:17234", "CHEBI:16236", "CHEBI:15377", "CHEBI:4167"],
        out_path=background,
        use_api=False,
    )
    with contextlib.redirect_stdout(io.StringIO()):
        results, *_ = (
            run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
                ["CHEBI:17234", ["CHEBI:16236"]],
                narrow_background_leaves_json=str(background),
                count="entries",
            )
        )
    assert results["entry_counting"]["n_study"] == 2
    assert results["entry_counting"]["n_background"] == 4
    (hexose,) = (
        r
        for r in results["all_tested_results"].values()
        if r.get("chebi_id") == "CHEBI:18133"
    )
    assert (hexose["n_ss_annotated"], hexose["n_bg_annotated"]) == (1, 2)


def test_elim_removes_metabolites_from_ancestors(tmp_path):
    from chebin.calculations.elim_scoring import elim_rescore

    path = _background(
        tmp_path,
        {
            "glucose": {"status": "ok", "leaves": [L1, L2]},
            "x3": {"status": "ok", "leaves": [L3]},
            "x4": {"status": "ok", "leaves": [L4]},
            "x5": {"status": "ok", "leaves": [L5]},
        },
    )
    counting = EntryCounting(
        [[C2], [L3]],
        path,
        CLASS_TO_LEAVES,
        ALL_LEAVES,
        expand_background=True,
    )
    results = counting.enrichment("structural", [C1, C2], [], CLASS_TO_LEAVES, {})
    # cutoff 1: every class counts as significant, so glucose (C2) is removed
    # from hexose (C1) as one metabolite, from C1 and from the totals.
    elim_rescore(
        results,
        {C2: [C1]},
        counting.units_under(CLASS_TO_LEAVES, {}),
        cutoff=1.0,
    )
    hexose = results[C1]
    assert (hexose["n_ss_eliminated"], hexose["n_bg_eliminated"]) == (1, 1)
    assert (hexose["n_ss_annotated"], hexose["n_ss_leaves"]) == (1, 1)
    assert (hexose["n_bg_annotated"], hexose["n_bg_leaves"]) == (1, 3)
    assert results[C2]["n_ss_eliminated"] == 0


@needs_data
def test_metabolite_count_with_elim_on_real_data(tmp_path):
    from chebin.calculations.user_background import build_user_background
    from chebin.preparing_data.wikidata.narrow_background_fishers import (
        run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
    )

    background = tmp_path / "own.json"
    build_user_background(
        ["CHEBI:17234", "CHEBI:16236", "CHEBI:15377", "CHEBI:4167"],
        out_path=background,
        use_api=False,
    )
    with contextlib.redirect_stdout(io.StringIO()):
        results, *_ = (
            run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
                ["CHEBI:17234", ["CHEBI:16236"]],
                narrow_background_leaves_json=str(background),
                count="entries",
                scoring="elim",
            )
        )
    assert results["scoring"]["method"] == "elim"
    assert results["correction"]["method"] == "none"
    for r in results["all_tested_results"].values():
        assert r["scoring"] == "elim"
        assert r["counted"] == "metabolites"
