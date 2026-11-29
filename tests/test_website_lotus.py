"""The "any organism (LOTUS)" background on the website.

Search, validation and the on-demand build run on a toy LOTUS folder; the full
analysis only runs when the real data folder (with data/lotus) is there.
"""

import contextlib
import io
import json
import os
import sys
from pathlib import Path

import pandas as pd
import pytest

from chebin.calculations import lotus_backgrounds
from chebin.calculations.data_files import resolve_narrow_background_leaves_json
from chebin.config import data_path
from chebin.preparing_data.lotus.compound_table import MANIFEST_FILE, TABLE_FILE

WEBSITE_DIR = Path(__file__).resolve().parents[1] / "website"
PROJECT_DIR = WEBSITE_DIR.parent

needs_lotus_data = pytest.mark.skipif(
    not (
        os.path.exists(data_path("class_to_leaf_descendants_map.json"))
        and os.path.exists(data_path("lotus/compound_leaves.tsv"))
        and os.path.exists(data_path("lotus/taxon_index.csv"))
    ),
    reason="needs the generated data folder with data/lotus",
)


@pytest.fixture(scope="module")
def website_app():
    cwd = os.getcwd()
    sys.path.insert(0, str(WEBSITE_DIR))
    try:
        import app
    finally:
        sys.path.remove(str(WEBSITE_DIR))
        os.chdir(cwd)
    return app


@pytest.fixture
def client(website_app, monkeypatch):
    monkeypatch.chdir(PROJECT_DIR)
    return website_app.app.test_client()


@pytest.fixture
def toy_lotus(tmp_path, monkeypatch):
    """Genus Q10 with species Q11 (few compounds) and Arabidopsis-like Q158695."""
    pd.DataFrame(
        {
            "taxon": [10, 11, 158695],
            "scientific_name": ["Toyus", "Toyus minor", "Arabidopsis thaliana"],
            "common_name": [None, "little toy", "thale cress"],
            "rank": ["genus", "species", "species"],
            "n_compounds": [3, 1, 2],
        },
    ).to_csv(tmp_path / "taxonomy.csv", index=False)
    pd.DataFrame({"taxon": [11], "parent": [10]}).to_csv(
        tmp_path / "taxon_parents.csv",
        index=False,
    )
    pd.DataFrame(
        {"compound": [1, 2, 3], "taxon": [11, 10, 158695], "ref_qid": [7, 8, 9]},
    ).to_csv(tmp_path / "occurrences.csv", index=False)
    pd.DataFrame(
        {
            "compound": [1, 2, 3],
            "name": ["a", "b", "c"],
            "inchikeys": ["A", "B", "C"],
            "source": ["inchikey"] * 3,
            "status": ["ok"] * 3,
            "chebi_ids": ["CHEBI_1", "CHEBI_2", "CHEBI_3"],
            "n_leaves": [1, 1, 1],
            "leaves": ["CHEBI_1", "CHEBI_2", "CHEBI_3"],
        },
    ).to_csv(tmp_path / TABLE_FILE, sep="\t", index=False)
    (tmp_path / MANIFEST_FILE).write_text(json.dumps({"built_at": "t"}))
    (tmp_path / "manifest.json").write_text(
        json.dumps({"downloaded_at": "2026-11-27T18:30:00+00:00"}),
    )
    pd.DataFrame(
        {
            "taxon": [10, 11, 158695],
            "scientific_name": ["Toyus", "Toyus minor", "Arabidopsis thaliana"],
            "common_name": [None, "little toy", "thale cress"],
            "rank": ["genus", "species", "species"],
            "kingdom": ["Plantae"] * 3,
            "n_compounds": [300, 5, 1010],
            "n_compounds_with_leaves": [250, 5, 853],
            "n_leaves": [900, 120, 2823],
        },
    ).to_csv(tmp_path / "taxon_index.csv", index=False)
    monkeypatch.setattr(lotus_backgrounds, "lotus_dir", lambda: tmp_path)
    lotus_backgrounds._cache.clear()
    yield tmp_path
    lotus_backgrounds._cache.clear()


def test_search_ranks_exact_and_prefix_matches_first(client, toy_lotus):
    results = client.get("/lotus_taxa?q=toyus").get_json()["results"]
    assert [r["name"] for r in results] == ["Toyus", "Toyus minor"]
    assert results[0]["value"] == "lotus:Q10"


def test_search_flags_few_compounds_and_finds_common_names(client, toy_lotus):
    (hit,) = client.get("/lotus_taxa?q=little").get_json()["results"]
    assert hit["name"] == "Toyus minor"
    assert hit["few_compounds"] is True


def test_arabidopsis_in_the_search_is_the_quick_option(client, toy_lotus):
    (hit,) = client.get("/lotus_taxa?q=thale cress").get_json()["results"]
    assert hit["value"] == "arabidopsis_thaliana"


def test_search_by_qid_and_short_queries(client, toy_lotus):
    assert client.get("/lotus_taxa?q=Q11").get_json()["results"][0]["qid"] == "Q11"
    assert client.get("/lotus_taxa?q=t").get_json()["results"] == []


@pytest.mark.parametrize("value", ["lotus:Q99", "lotus:../../etc/passwd", "lotus:"])
def test_only_indexed_taxa_can_be_chosen(client, toy_lotus, value):
    with contextlib.redirect_stdout(io.StringIO()):
        response = client.post(
            "/submission",
            data={"study_set": "CHEBI:17234", "background": value},
        )
    assert "Background unavailable" in response.get_data(as_text=True)


def test_a_lotus_background_is_built_once_and_resolved_like_a_path(toy_lotus):
    path = resolve_narrow_background_leaves_json("lotus:Q10")
    assert path == str(toy_lotus / "backgrounds" / "Q10_leaves.json")
    leaves = json.loads(Path(path).read_text())["narrow_leaves"]
    assert leaves == [
        "http://purl.obolibrary.org/obo/CHEBI_1",
        "http://purl.obolibrary.org/obo/CHEBI_2",
    ]
    mtime = Path(path).stat().st_mtime
    assert resolve_narrow_background_leaves_json("lotus:Q10") == path
    assert Path(path).stat().st_mtime == mtime


def test_start_page_offers_lotus_and_the_new_lotus_link(client, toy_lotus):
    html = client.get("/").get_data(as_text=True)
    assert "Any organism (LOTUS)" in html
    assert "lotus-initiative.github.io/lotus-explore-rs" in html
    assert "adafede.github.io" not in html


@needs_lotus_data
def test_analysis_with_a_lotus_background_shows_it_in_the_results(client):
    with contextlib.redirect_stdout(io.StringIO()):
        response = client.post(
            "/submission",
            data={
                "study_set": "CHEBI:17234\nCHEBI:16236",
                "classification": "structural",
                "background": "lotus:Q843136",
                "expand_background": "true",
            },
        )
    html = response.get_data(as_text=True)
    assert response.status_code == 200
    assert "Q843136" in html
    assert "# Background: LOTUS Penicillium (Q843136)" in html
    assert 'value="lotus:Q843136" data-lotus-radio' in html
