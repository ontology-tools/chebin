"""The skeleton match: stereo-unspecified structures -> their ChEBI stereoisomers.

Runs on a toy leaf table, so it needs neither the data folder nor the network.
"""

import pandas as pd
import pytest

from chebin.calculations import smiles_lookup
from chebin.preparing_data.skeleton_match import (
    is_isotope_labelled,
    load_skeleton_index,
    skeleton_match,
)

# Alanine: L- and D-forms, a deuterated and a 13C-labelled form share the
# skeleton (first block) and protonation (last block).
ALANINE_NO_STEREO = "QNAYBMKLOCPYGJ-UHFFFAOYSA-N"
ALANINE_SMILES = "CC(N)C(=O)O"


@pytest.fixture
def leaf_table(tmp_path):
    path = tmp_path / "leaves.csv"
    pd.DataFrame(
        {
            "IRI": [
                "http://purl.obolibrary.org/obo/CHEBI_16977",
                "http://purl.obolibrary.org/obo/CHEBI_15570",
                "http://purl.obolibrary.org/obo/CHEBI_900",
                "http://purl.obolibrary.org/obo/CHEBI_901",
            ],
            "SMILES": [
                "C[C@H](N)C(=O)O",
                "C[C@@H](N)C(=O)O",
                "[2H]C([2H])([2H])[C@H](N)C(=O)O",
                "[13CH3][C@H](N)C(=O)O",
            ],
            "Classification": ["structural"] * 4,
            "InChIKey": [
                "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
                "QNAYBMKLOCPYGJ-UWTATZPHSA-N",
                "QNAYBMKLOCPYGJ-XXXXXXXXSA-N",
                "QNAYBMKLOCPYGJ-YYYYYYYYSA-N",
            ],
        },
    ).to_csv(path, index=False)
    return path


@pytest.mark.parametrize(
    ("smiles", "labelled"),
    [
        ("[13CH3]C(=O)O", True),
        ("[2H]OC", True),
        ("[18OH2]", True),
        ("C[C@H](N)C(=O)O", False),
        ("[NH4+]", False),
        (None, False),
    ],
)
def test_isotope_labelled_smiles(smiles, labelled):
    assert is_isotope_labelled(smiles) is labelled


def test_index_leaves_out_isotope_labelled_leaves(leaf_table):
    index = load_skeleton_index(leaf_table)
    assert skeleton_match(ALANINE_NO_STEREO, index) == ["CHEBI_15570", "CHEBI_16977"]


def test_only_stereo_unspecified_inchikeys_match(leaf_table):
    index = load_skeleton_index(leaf_table)
    assert skeleton_match("QNAYBMKLOCPYGJ-REOHCLBHSA-N", index) is None
    assert skeleton_match("QNAYBMKLOCPYGJ-UHFFFAOYSA-M", index) is None
    assert skeleton_match(None, index) is None


def _stub_lookup_finds_nothing(monkeypatch):
    calls = []

    def post(url, payload, label):
        calls.append(url)
        if url == smiles_lookup.CHEBIFIER_DETAILS_URL:
            return {"models": {"ChEBI Lookup": {"chebi_ids": []}}}, None
        return {"direct_parents": [[["33704", "alpha-amino acid"]]]}, None

    monkeypatch.setattr(smiles_lookup, "_post_chebifier_json", post)
    return calls


def test_study_set_structure_without_stereo_links_to_its_stereoisomers(
    monkeypatch,
    leaf_table,
):
    monkeypatch.setattr(smiles_lookup, "_local_maps", ({}, {}, {}, {}))
    monkeypatch.setattr(
        smiles_lookup,
        "_skeleton_index",
        load_skeleton_index(leaf_table),
    )
    calls = _stub_lookup_finds_nothing(monkeypatch)
    chebi_ids, resolved, _, failure, _, match_type = (
        smiles_lookup.convert_smiles_to_chebi(
            ALANINE_SMILES,
            use_parents=True,
            return_match_type=True,
        )
    )
    assert chebi_ids == ["CHEBI:15570", "CHEBI:16977"]
    assert resolved is True
    assert failure is None
    assert match_type == "stereoisomers"
    # ChEBI Lookup first, as for the backgrounds; Chebifier is not needed.
    assert calls == [smiles_lookup.CHEBIFIER_DETAILS_URL]


def test_no_skeleton_match_without_use_parents(monkeypatch, leaf_table):
    monkeypatch.setattr(smiles_lookup, "_local_maps", ({}, {}, {}, {}))
    monkeypatch.setattr(
        smiles_lookup,
        "_skeleton_index",
        load_skeleton_index(leaf_table),
    )
    _stub_lookup_finds_nothing(monkeypatch)
    chebi_ids, resolved, _, failure, _ = smiles_lookup.convert_smiles_to_chebi(
        ALANINE_SMILES,
    )
    assert chebi_ids == []
    assert resolved is False
    assert failure == "no_chebi_match"


def test_saved_hmdb_rows_get_the_skeleton_match_again(leaf_table):
    from chebin.preparing_data.wikidata.find_missing_chebis import (
        apply_skeleton_match,
    )

    df = pd.DataFrame(
        {
            "inchikey": [ALANINE_NO_STEREO, ALANINE_NO_STEREO, ALANINE_NO_STEREO],
            "chebi_id": [
                "CHEBI_33704",
                "CHEBI_15570|CHEBI_16977|CHEBI_900",  # made with a labelled leaf
                "CHEBI_16977",
            ],
            "chebi_source": [
                "parents_compounds",
                "skeleton_stereo_unspecified",
                "inchikey",  # an exact match is never replaced
            ],
        },
    )
    assert apply_skeleton_match(df, skeleton_index=load_skeleton_index(leaf_table)) == 2
    assert df["chebi_id"].tolist() == [
        "CHEBI_15570|CHEBI_16977",
        "CHEBI_15570|CHEBI_16977",
        "CHEBI_16977",
    ]
    assert df["chebi_source"].tolist()[:2] == ["skeleton_stereo_unspecified"] * 2
