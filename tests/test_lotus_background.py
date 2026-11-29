"""Backgrounds for any LOTUS taxon, built from the compound table.

Toy taxonomy (no network, no ChEBI files):

    genus (Q10)
     ├─ species A (Q11): compounds 1, 2
     └─ species B (Q12): compounds 2, 3, 4
"""

import json

import pandas as pd
import pytest

from chebin.calculations.chebi_ids import lowest_chebi_id_map
from chebin.preparing_data.lotus.build_background import (
    AmbiguousTaxonError,
    LotusData,
    background_path,
    build_background,
)
from chebin.preparing_data.lotus.compound_table import MANIFEST_FILE, TABLE_FILE

IRI = "http://purl.obolibrary.org/obo/"


@pytest.fixture
def lotus(tmp_path):
    pd.DataFrame(
        {
            "taxon": [10, 11, 12],
            "scientific_name": ["Genus", "Genus alpha", "Genus beta"],
            "common_name": [None, "alpha plant", None],
            "rank": ["genus", "species", "species"],
            "n_compounds": [4, 2, 3],
        },
    ).to_csv(tmp_path / "taxonomy.csv", index=False)
    pd.DataFrame({"taxon": [11, 12], "parent": [10, 10]}).to_csv(
        tmp_path / "taxon_parents.csv",
        index=False,
    )
    pd.DataFrame(
        {
            "compound": [1, 2, 2, 3, 4],
            "taxon": [11, 11, 12, 12, 12],
            "ref_qid": [100, 101, 102, 103, 104],
        },
    ).to_csv(tmp_path / "occurrences.csv", index=False)
    pd.DataFrame(
        {
            "compound": [1, 2, 3],
            "name": ["one", "two", "three"],
            "inchikeys": ["A", "B", "C"],
            "source": ["inchikey", "chebifier_parents", "chebifier_parents"],
            "status": ["ok", "ok", "over_cap"],
            "chebi_ids": ["CHEBI_1", "CHEBI_50", "CHEBI_60|CHEBI_61"],
            "n_leaves": [1, 2, 0],
            "leaves": ["CHEBI_1", "CHEBI_1|CHEBI_2", ""],
        },
    ).to_csv(tmp_path / TABLE_FILE, sep="\t", index=False)
    (tmp_path / MANIFEST_FILE).write_text(
        json.dumps({"built_at": "t", "leaf_expansion_limit": 150}),
    )
    return tmp_path


def test_a_species_gets_the_union_of_its_compounds_leaves(lotus):
    payload = LotusData(lotus).background("Q11")
    assert payload["narrow_leaves"] == [f"{IRI}CHEBI_1", f"{IRI}CHEBI_2"]
    assert payload["counts"]["compounds"] == 2


def test_a_genus_includes_its_species(lotus):
    payload = LotusData(lotus).background("Genus")
    assert payload["counts"] == {
        "compounds": 4,
        "ok": 2,
        "over_cap": 1,
        "unresolved": 0,
        "unknown_id": 0,
        "not_mapped": 1,  # compound 4 is not in the table
        "leaves": 2,
    }
    assert payload["entries"]["Q3"]["status"] == "over_cap"
    assert "leaves" not in payload["entries"]["Q3"]


def test_common_name_and_ambiguous_names(lotus):
    assert LotusData(lotus).background("Alpha Plant")["taxon"] == "Q11"
    with pytest.raises(AmbiguousTaxonError):
        LotusData(lotus).background("Nothing like this")


def test_build_background_saves_by_qid(lotus):
    payload = build_background("Q12", lotus)
    assert payload["path"] == str(background_path(lotus, "Q12"))
    saved = json.loads(background_path(lotus, "Q12").read_text())
    assert saved["narrow_leaves"] == [f"{IRI}CHEBI_1", f"{IRI}CHEBI_2"]


def test_lowest_chebi_id_wins_a_shared_key():
    assert lowest_chebi_id_map(
        ["K", "K", "K", "S"],
        [f"{IRI}CHEBI_58095", f"{IRI}CHEBI_17295", "CHEBI_749163", "CHEBI_5"],
    ) == {"K": f"{IRI}CHEBI_17295", "S": "CHEBI_5"}
