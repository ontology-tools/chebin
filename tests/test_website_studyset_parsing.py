"""Tests for the website's study-set parser (website/app.py parse_studyset).

This is where a pasted study set turns into the ID list the analysis runs on, so
it is where a ChEBI ID written in an unexpected format used to be lost: the whole
run came back empty with nothing to say why. The parser is also the only place
that has to deal with IDs whose prefix contains a space ("CHEBI ID: 17079"),
since it splits lines on whitespace to pick up the optional weight column.
"""

import os
import sys
from pathlib import Path

import pytest

from chebin.calculations import smiles_lookup

WEBSITE_DIR = Path(__file__).resolve().parents[1] / "website"

pytestmark = pytest.mark.usefixtures("empty_local_maps")


@pytest.fixture(scope="module")
def website_app():
    """Import website/app.py, leaving the working directory as we found it.

    app.py chdirs to the project root and points chebin at its data folder on
    import (the website relies on both), neither of which should leak into the
    rest of the suite.
    """
    cwd = os.getcwd()
    sys.path.insert(0, str(WEBSITE_DIR))
    try:
        import app
    finally:
        sys.path.remove(str(WEBSITE_DIR))
        os.chdir(cwd)
    return app


@pytest.fixture
def parse(website_app):
    """parse_studyset() inside a request context, since it reads the session."""

    def _parse(text):
        with website_app.app.test_request_context():
            from flask import session

            # Keep SMILES resolution off the network: nothing here is a SMILES.
            session["smiles_option"] = "exclude"
            return website_app.parse_studyset(text)

    return _parse


@pytest.mark.parametrize(
    "text",
    [
        "CHEBI:17079",
        "chebi:17079",
        "ChEBI:17079",
        "CHEBI_17079",
        "CHEBI 17079",
        "CHEBI ID: 17079",
        "CHEBI ID:17079",
        "chebi id 17079",
        "17079",
        "  CHEBI:17079  ",
        "http://purl.obolibrary.org/obo/CHEBI_17079",
    ],
)
def test_every_id_format_reaches_the_study_set(parse, text):
    studyset, weights, diagnostics = parse(text)
    assert studyset == ["CHEBI_17079"]
    assert weights == {}
    assert diagnostics["unresolved_smiles"] == []
    assert diagnostics["ambiguous_smiles_matches"] == []
    assert diagnostics["unrecognised_entries"] == []


def test_mixed_formats_in_one_submission(parse):
    studyset, _, _ = parse("CHEBI:17079\nchebi:46816\nCHEBI ID: 31463\n28426")
    assert studyset == ["CHEBI_17079", "CHEBI_46816", "CHEBI_31463", "CHEBI_28426"]


def test_weights_survive_a_spaced_prefix(parse):
    """The weight column still lines up once "CHEBI ID: 17079" is one token."""
    studyset, weights, _ = parse("CHEBI ID: 17079\t0.7665\nchebi:46816 0.7465")
    assert studyset == ["CHEBI_17079", "CHEBI_46816"]
    assert weights == {"CHEBI_17079": 0.7665, "CHEBI_46816": 0.7465}


def test_bare_ids_with_weights(parse):
    studyset, weights, _ = parse("17079 0.7665")
    assert studyset == ["CHEBI_17079"]
    assert weights == {"CHEBI_17079": 0.7665}


def test_two_bare_ids_are_not_an_id_and_a_weight(parse):
    """Ambiguous on its own, and read as IDs: a weight has to be a decimal here."""
    studyset, weights, _ = parse("17079 17080")
    assert studyset == ["CHEBI_17079", "CHEBI_17080"]
    assert weights == {}


def test_comma_separated_bare_ids(parse):
    studyset, weights, _ = parse("17079, 17080, 17081")
    assert studyset == ["CHEBI_17079", "CHEBI_17080", "CHEBI_17081"]
    assert weights == {}


def test_prefixed_id_keeps_a_whole_number_weight(parse):
    """With a prefix there is no ambiguity, so an integer weight still counts."""
    studyset, weights, _ = parse("CHEBI:17079 2")
    assert studyset == ["CHEBI_17079"]
    assert weights == {"CHEBI_17079": 2.0}


@pytest.mark.parametrize(
    "text",
    ["CHEBI:17079 0.9\nCHEBI:17079 0.2", "CHEBI:17079 0.2\nCHEBI:17079 0.9"],
    ids=["highest-first", "highest-last"],
)
def test_repeated_class_keeps_its_highest_weight(parse, text):
    """Whichever line comes last, a repeated class keeps the highest weight."""
    _, weights, _ = parse(text)
    assert weights == {"CHEBI_17079": 0.9}


@pytest.mark.parametrize(
    "smiles_weights",
    [{"CCO": 0.9, "OCC": 0.2}, {"OCC": 0.2, "CCO": 0.9}],
    ids=["highest-first", "highest-last"],
)
def test_structures_sharing_a_class_keep_the_highest_weight(
    monkeypatch,
    smiles_weights,
):
    """Two structures resolving to one class (e.g. a shared predicted parent)."""
    monkeypatch.setattr(
        smiles_lookup,
        "convert_smiles_to_chebi",
        lambda *a, **k: (["CHEBI:25810"], True, None, None, []),
    )
    weights, *_ = smiles_lookup.smiles_weights_to_chebi_weights(smiles_weights)
    assert weights == {"CHEBI:25810": 0.9}


def test_blank_input(parse):
    studyset, weights, diagnostics = parse("   \n\n  ")
    assert (studyset, weights) == ([], {})
    assert not any(diagnostics[key] for key in diagnostics)


GLUCOSE_INCHI = (
    "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2/t2-,3-,4+,5-,6?/m1/s1"
)


def test_inchi_is_one_entry(website_app):
    """An InChI contains commas, so a plain comma split scattered it into six."""
    assert website_app._split_entries(GLUCOSE_INCHI) == [GLUCOSE_INCHI]


def test_inchi_keeps_its_weight_column(website_app):
    parts = website_app._split_entries(f"{GLUCOSE_INCHI}\t0.5")
    assert parts == [GLUCOSE_INCHI, "0.5"]
    assert website_app._line_weight(parts) == 0.5


def test_commas_still_separate_non_inchi_entries(website_app):
    assert website_app._split_entries("CCO, CHEBI:17079,17080") == [
        "CCO",
        "CHEBI:17079",
        "17080",
    ]


def test_unreadable_structure_is_reported_not_analysed(parse, monkeypatch):
    """The reported crash: an unreadable SMILES used to be sent to Chebifier."""

    def forbidden(*args, **kwargs):
        raise AssertionError("made a network call")

    monkeypatch.setattr(smiles_lookup.requests, "post", forbidden)

    studyset, _, diagnostics = parse("CHEBI:17079\nCCO=OOOO")
    assert studyset == ["CHEBI_17079"]
    assert diagnostics["unrecognised_entries"] == ["CCO=OOOO"]
    assert diagnostics["unresolved_smiles"] == []


def test_junk_entry_is_reported_rather_than_silently_dropped(parse):
    """`Xx99` is neither a ChEBI ID nor a structure; it used to vanish."""
    studyset, _, diagnostics = parse("CHEBI:17079, Xx99")
    assert studyset == ["CHEBI_17079"]
    assert diagnostics["unrecognised_entries"] == ["Xx99"]


def test_iris_are_still_accepted(parse):
    """The unrecognised check must not reject an IRI: ChEBI's folds to its ID, and a
    non-ChEBI one keeps normalize_id's documented pass-through."""
    studyset, _, diagnostics = parse(
        "http://purl.obolibrary.org/obo/CHEBI_17079\nhttp://example.org/obo/GO_0008150",
    )
    assert studyset == ["CHEBI_17079", "http://example.org/obo/GO_0008150"]
    assert diagnostics["unrecognised_entries"] == []


def test_junk_with_a_weight_is_reported_and_carries_no_weight(parse):
    studyset, weights, diagnostics = parse("Xx99 0.5")
    assert studyset == []
    assert weights == {}
    assert diagnostics["unrecognised_entries"] == ["Xx99"]


def test_every_entry_is_recorded_with_its_ids(parse):
    _, _, diagnostics = parse("CHEBI:17079\nXx99\nCHEBI:35222 2.5")
    assert diagnostics["submitted_entries"] == [
        {"entry": "CHEBI:17079", "ids": ["CHEBI_17079"], "linked_via": "id"},
        {"entry": "Xx99", "ids": [], "linked_via": None},
        {"entry": "CHEBI:35222", "ids": ["CHEBI_35222"], "linked_via": "id"},
    ]


def test_structures_linked_through_predicted_parents_are_marked(
    website_app,
    monkeypatch,
):
    def fake_convert(entry, use_parents=False, return_match_type=False):
        if entry == "CCO":
            return (["CHEBI:16236"], True, None, None, [], "exact")
        return (["CHEBI:25810"], True, None, None, [], "predicted_parents")

    monkeypatch.setattr(website_app, "convert_smiles_to_chebi", fake_convert)
    with website_app.app.test_request_context():
        from flask import session

        session["smiles_option"] = "use_parents"
        _, _, diagnostics = website_app.parse_studyset("CCO\nCC(=O)OC1CCCCC1")
    assert [e["linked_via"] for e in diagnostics["submitted_entries"]] == [
        "exact",
        "predicted_parents",
    ]


def test_entry_summary_counts_rejected_and_unlinked_entries(website_app):
    submitted = [
        {"entry": "CHEBI:17234", "ids": ["CHEBI_17234"]},
        {"entry": "CHEBI:17234", "ids": ["CHEBI_17234"]},  # typed twice: counted once
        {"entry": "Xx99", "ids": []},  # rejected before the analysis
        {"entry": "CHEBI:35222", "ids": ["CHEBI_35222"]},  # dropped by the analysis
        {"entry": "CCO", "ids": ["CHEBI_16236", "CHEBI_35222"]},  # one ID linked
    ]
    results = {"unlinked_inputs": [{"input": "CHEBI:35222"}]}
    summary = website_app.summarise_entries(submitted, results)
    expected = {
        "submitted": 4,
        "analysed": 2,
        "not_analysed": 2,
        "via_predicted_parents": 0,
        "via_stereoisomers": 0,
    }
    assert {key: summary[key] for key in expected} == expected


def test_entry_summary_counts_predicted_parent_links(website_app):
    submitted = [
        {"entry": "CCO", "ids": ["CHEBI_16236"], "linked_via": "exact"},
        {"entry": "C1", "ids": ["CHEBI_25810"], "linked_via": "predicted_parents"},
        # Linked through predicted parents, but none of them could be analysed.
        {"entry": "C2", "ids": ["CHEBI_35222"], "linked_via": "predicted_parents"},
    ]
    results = {"unlinked_inputs": [{"input": "CHEBI:35222"}]}
    summary = website_app.summarise_entries(submitted, results)
    assert summary["analysed"] == 2
    assert summary["via_predicted_parents"] == 1


def test_study_set_breakdown_is_per_entry(website_app):
    # A structure linked to two stereoisomer leaves is one entry with 2 leaves.
    submitted = [
        {"entry": "CHEBI:17234", "ids": ["CHEBI_17234"]},
        {"entry": "OC1C(O)", "ids": ["CHEBI_1", "CHEBI_2"]},
    ]
    results = {
        "study_set": ["l1", "l2", "l3", "l4", "l5"],
        "study_set_inputs": [
            {
                "input": "CHEBI:17234",
                "name": "glucose",
                "leaves": ["CHEBI:3", "CHEBI:4", "CHEBI:5"],
            },
            {"input": "CHEBI:1", "name": "a", "leaves": ["CHEBI:1"]},
            {"input": "CHEBI:2", "name": "b", "leaves": ["CHEBI:2"]},
        ],
    }
    summary = website_app.summarise_entries(submitted, results)
    glucose, structure = summary["study_set"]
    assert (glucose["entry"], glucose["input"], glucose["n_leaves"]) == (
        None,
        "CHEBI:17234",
        3,
    )
    assert structure["entry"] == "OC1C(O)"
    assert structure["linked_to"] == [("CHEBI:1", "a"), ("CHEBI:2", "b")]
    assert structure["n_leaves"] == 2
    assert summary["study_set_csv_lines"] == [
        "# Study set: 2 inputs linked to 5 leaves",
        (
            "# Inputs linked to several leaves: glucose (CHEBI:17234) 3; "
            "OC1C(O) → a (CHEBI:1), b (CHEBI:2) 2"
        ),
        (
            "# Warning: 2 inputs dominate the study set (20% or more of its "
            "leaves): glucose (CHEBI:17234) makes up 3 of 5 study-set leaves (60%); "
            "OC1C(O) → a (CHEBI:1), b (CHEBI:2) makes up 2 of 5 study-set leaves (40%)"
        ),
    ]
