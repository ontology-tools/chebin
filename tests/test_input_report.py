"""Inputs that can't be linked to an analysed leaf are counted and explained.

They used to be dropped silently: a role ID, an ID that doesn't exist or an old
ID ChEBI has replaced ran as if it had never been submitted.
"""

import contextlib
import io
import os

import pytest

from chebin.calculations.data_files import REPLACED_BY_MAP
from chebin.config import data_path

needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated ChEBI data folder",
)
needs_replaced_by_map = pytest.mark.skipif(
    not os.path.exists(data_path(REPLACED_BY_MAP)),
    reason="needs the replaced-by map in the data folder",
)
needs_human_background = pytest.mark.skipif(
    not os.path.exists(data_path("human_entities_leaves.json")),
    reason="needs the human background data file",
)

GLUCOSE = "CHEBI:17234"
INHIBITOR = "CHEBI:35222"  # a role
ROLE_ROOT = "CHEBI:50906"  # "role" itself
MISSING = "CHEBI:99999999"
OLD_ID = "CHEBI:1000"  # replaced by CHEBI:16713


def _quiet(func, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args, **kwargs)


def _reasons(results):
    return {item["input"]: item["reason"] for item in results["unlinked_inputs"]}


@needs_data
class TestFisher:
    def test_all_linked(self):
        from chebin.calculations.fishers_calculations import run_enrichment_analysis

        results, _ = _quiet(run_enrichment_analysis, [GLUCOSE, "CHEBI:15422"])
        assert results["input_summary"] == {
            "submitted": 2,
            "linked": 2,
            "not_linked": 0,
        }
        assert results["unlinked_inputs"] == []

    def test_unlinked_inputs_are_reported_with_a_reason(self):
        from chebin.calculations.fishers_calculations import run_enrichment_analysis

        inputs = [GLUCOSE, INHIBITOR, ROLE_ROOT, MISSING, GLUCOSE]
        results, _ = _quiet(run_enrichment_analysis, inputs)
        assert results["input_summary"] == {
            "submitted": 4,
            "linked": 1,
            "not_linked": 3,
        }
        assert _reasons(results) == {
            INHIBITOR: "role",
            ROLE_ROOT: "role",
            MISSING: "not_in_chebi",
        }
        inhibitor = next(
            i for i in results["unlinked_inputs"] if i["input"] == INHIBITOR
        )
        assert inhibitor["name"] == "inhibitor"
        assert "role" in inhibitor["message"]

    @needs_replaced_by_map
    def test_old_id_names_its_replacement(self):
        from chebin.calculations.fishers_calculations import run_enrichment_analysis

        results, _ = _quiet(run_enrichment_analysis, [GLUCOSE, OLD_ID])
        [old] = results["unlinked_inputs"]
        assert old["reason"] == "replaced"
        assert old["replaced_by"] == "CHEBI:16713"
        assert "CHEBI:16713" in old["message"]

    def test_plain_strategy_reports_too(self):
        from chebin.calculations.fishers_calculations import (
            run_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        results, _ = _quiet(
            run_enrichment_analysis_plain_enrich_pruning_strategy,
            [GLUCOSE, INHIBITOR],
        )
        assert _reasons(results) == {INHIBITOR: "role"}


@needs_data
def test_weighted_reports_unlinked_inputs():
    from chebin.calculations.weighted_calculations import (
        run_weighted_enrichment_analysis,
    )

    results, _ = _quiet(
        run_weighted_enrichment_analysis,
        {GLUCOSE: 2.0, "CHEBI:15422": 1.0, MISSING: 1.0},
    )
    assert results["input_summary"]["not_linked"] == 1
    assert _reasons(results) == {MISSING: "not_in_chebi"}


@needs_data
@needs_human_background
def test_narrow_without_expansion_reports_inputs_outside_the_background():
    from chebin.preparing_data.wikidata.narrow_background_fishers import (
        run_narrow_background_enrichment_analysis,
    )

    # A 13C-labelled glucose: a ChEBI leaf, but not in the human background.
    labelled = "CHEBI:134625"
    results = _quiet(
        run_narrow_background_enrichment_analysis,
        [GLUCOSE, labelled, INHIBITOR],
        narrow_background_leaves_json="human",
        expand_background=False,
    )[0]
    assert _reasons(results) == {
        labelled: "outside_background",
        INHIBITOR: "role",
    }


PHOSPHATE = "CHEBI:26020"  # a class with over 8,000 leaves
PHOSPHATE_IRI = "http://purl.obolibrary.org/obo/CHEBI_26020"


def _assert_phosphate_left_out(results):
    [item] = results["unlinked_inputs"]
    assert item["input"] == PHOSPHATE
    assert item["reason"] == "too_general"
    assert item["n_leaves"] > 50
    assert "more specific" in item["message"]
    assert len(results["study_set"]) == 17  # glucose's leaves only


@needs_data
def test_a_class_over_the_study_set_limit_is_left_out_and_reported():
    from chebin.calculations.fishers_calculations import run_enrichment_analysis

    results, _ = _quiet(run_enrichment_analysis, [GLUCOSE, PHOSPHATE])
    _assert_phosphate_left_out(results)
    assert results["input_summary"]["not_linked"] == 1


@needs_data
def test_weighted_leaves_out_a_class_over_the_limit():
    from chebin.calculations.weighted_calculations import (
        _propagate_weights_to_leaves,
        run_weighted_enrichment_analysis,
    )

    results, _ = _quiet(
        run_weighted_enrichment_analysis,
        {GLUCOSE: 2.0, PHOSPHATE: 1.0},
    )
    _assert_phosphate_left_out(results)
    # No weights for its leaves either.
    from chebin.calculations.data_files import load_data_files

    class_to_leaf_map, *_, leaves_csv, _, _ = load_data_files()
    weights = _propagate_weights_to_leaves(
        {PHOSPHATE_IRI: 1.0},
        class_to_leaf_map,
        leaves_csv,
    )
    assert weights == {}


@needs_data
@needs_human_background
def test_narrow_leaves_out_a_class_over_the_limit():
    from chebin.preparing_data.wikidata.narrow_background_fishers import (
        run_narrow_background_enrichment_analysis,
    )

    results = _quiet(
        run_narrow_background_enrichment_analysis,
        [GLUCOSE, PHOSPHATE],
        narrow_background_leaves_json="human",
    )[0]
    _assert_phosphate_left_out(results)


def test_replaced_by_map_is_read_from_the_owl(tmp_path):
    import json

    from chebin.preparing_data.pruning_smiles import map_replaced_classes

    owl = tmp_path / "mini.owl"
    owl.write_text(
        """<?xml version="1.0"?>
<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
         xmlns:owl="http://www.w3.org/2002/07/owl#"
         xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
         xmlns:obo="http://purl.obolibrary.org/obo/">
    <owl:Class rdf:about="http://purl.obolibrary.org/obo/CHEBI_1000">
        <obo:IAO_0100001 rdf:resource="http://purl.obolibrary.org/obo/CHEBI_16713"/>
        <owl:deprecated rdf:datatype="http://www.w3.org/2001/XMLSchema#boolean">true</owl:deprecated>
    </owl:Class>
    <owl:Class rdf:about="http://purl.obolibrary.org/obo/CHEBI_5">
        <owl:deprecated rdf:datatype="http://www.w3.org/2001/XMLSchema#boolean">true</owl:deprecated>
    </owl:Class>
    <owl:Class rdf:about="http://purl.obolibrary.org/obo/CHEBI_16713">
        <rdfs:label>2-aminopteridine-4,7-diol</rdfs:label>
    </owl:Class>
</rdf:RDF>
""",
    )
    out = tmp_path / "replaced.json"
    with contextlib.redirect_stdout(io.StringIO()):
        map_replaced_classes(str(owl), str(out))
    # Only deprecated classes with a replacement are mapped.
    assert json.loads(out.read_text()) == {"CHEBI_1000": "CHEBI_16713"}


def test_input_breakdown_and_csv_lines():
    from chebin.calculations.input_report import input_breakdown, study_set_header_lines

    iri = "http://purl.obolibrary.org/obo/CHEBI_"
    rows = input_breakdown(
        [
            {"input": "CHEBI:15422", "name": "ATP", "leaves": {f"{iri}15422"}},
            {
                "input": "CHEBI:17234",
                "name": "glucose",
                "leaves": {f"{iri}{i}" for i in range(1, 4)},
            },
        ],
        4,
    )
    assert [row["input"] for row in rows] == ["CHEBI:17234", "CHEBI:15422"]
    assert rows[0]["leaves"] == ["CHEBI:1", "CHEBI:2", "CHEBI:3"]
    assert rows[0]["n_leaves"] == 3
    assert rows[0]["share"] == 0.75
    lines = study_set_header_lines(
        {"study_set_inputs": rows, "study_set": ["a", "b", "c", "d"]},
    )
    assert lines == [
        "# Study set: 2 inputs linked to 4 leaves",
        "# Inputs linked to several leaves: glucose (CHEBI:17234) 3",
        (
            "# Warning: one input dominates the study set (20% or more of its "
            "leaves): glucose (CHEBI:17234) makes up 3 of 4 study-set leaves (75%)"
        ),
    ]


def _rows(n_leaves_per_input, n_study_leaves, warn=True):
    from chebin.calculations.input_report import input_breakdown

    return input_breakdown(
        [
            {"input": f"CHEBI:{i}", "leaves": {f"CHEBI:{i}_{j}" for j in range(n)}}
            for i, n in enumerate(n_leaves_per_input)
        ],
        n_study_leaves,
        warn=warn,
    )


def test_dominant_needs_several_leaves_and_20_percent():
    # 4 of 20 leaves is 20%: dominant; 3 of 20 is not; one leaf of 2 (50%)
    # is not either, as it can't be inflated.
    rows = _rows([4, 3] + [1] * 13, 20)
    assert [row["dominant"] for row in rows[:3]] == [True, False, False]
    assert not any(row["dominant"] for row in _rows([1, 1], 2))


def test_no_dominance_warning_when_counting_metabolites():
    assert not any(row["dominant"] for row in _rows([17, 1], 18, warn=False))


@needs_data
def test_run_reports_the_leaves_per_input(tmp_path):
    from chebin.calculations.fishers_calculations import run_enrichment_analysis

    csv_path = tmp_path / "results.csv"
    results, _ = _quiet(
        run_enrichment_analysis,
        [GLUCOSE, "CHEBI:15422"],
        csv_output_path=str(csv_path),
    )
    glucose, atp = results["study_set_inputs"]
    assert (glucose["input"], glucose["n_leaves"]) == (GLUCOSE, 17)
    assert "CHEBI:4167" in glucose["leaves"]  # D-glucose
    assert (atp["input"], atp["n_leaves"]) == ("CHEBI:15422", 1)
    assert csv_path.read_text().startswith(
        "# Study set: 2 inputs linked to 18 leaves\n"
        "# Inputs linked to several leaves: glucose (CHEBI:17234) 17\n"
        "# Warning: one input dominates the study set (20% or more of its "
        "leaves): glucose (CHEBI:17234) makes up 17 of 18 study-set leaves (94%)\n",
    )
